// Rigorous finite test for the full orders in Singh's Conjecture 7.1.
// Requires a strict IEEE 754 binary64 implementation respecting <cfenv>.
// MSVC x64: cl /O2 /EHsc /std:c++17 /fp:strict full.cpp
// GCC x86-64: g++ -O3 -std=c++17 -frounding-math -ffp-contract=off full.cpp -o full
#include <algorithm>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <vector>
#ifdef _MSC_VER
#pragma fenv_access(on)
#else
#pragma STDC FENV_ACCESS ON
#endif

using namespace std;
using Key = uint64_t;
struct Pair { double even=0, odd=0; };
using Row = vector<Pair>; // index i represents degree N-i
using Layer = map<Key,Row,greater<Key>>;

static void require(bool ok) {
    if (!ok) throw runtime_error("check failed");
}
static void mode(int direction) {
    require(fesetround(direction)==0 && fegetround()==direction);
    volatile double a=1.0, b=10.0;
    volatile double tenth=a/b;
    require(tenth==(direction==FE_UPWARD?0x1.999999999999ap-4:0x1.9999999999999p-4));
    volatile double z=numeric_limits<double>::min();
    volatile double half=z/2.0;
    require(half>0 && half<z);
    volatile double tiny=numeric_limits<double>::denorm_min();
    volatile double under=tiny/2.0;
    require(under==(direction==FE_UPWARD?tiny:0.0));
}
static Key join(Key a, Key b) {
    Key t=b/gcd(a,b);
    require(a <= numeric_limits<Key>::max()/t);
    return a*t;
}
static void add(Row &to, const Row &from, int shift, double weight, bool flip) {
    const int n=int(from.size())-shift;
    if (int(to.size())<n) to.resize(n);
    if (flip) {
        for (int i=0;i<n;++i) {
            to[i].even+=from[i+shift].odd*weight;
            to[i].odd+=from[i+shift].even*weight;
        }
    } else {
        for (int i=0;i<n;++i) {
            to[i].even+=from[i+shift].even*weight;
            to[i].odd+=from[i+shift].odd*weight;
        }
    }
}
static Row solve(int N, int direction) {
    mode(direction);
    vector<int> largest(N+1,1);
    for (int p=2;p<=N;++p) if (largest[p]==1)
        for (int j=p;j<=N;j+=p) largest[j]=p;
    Layer layer;
    layer[1].resize(N+1);
    layer[1][N].even=1;
    size_t peak=0;
    for (int p=N;p>=1;--p) {
        if (largest[p]!=p) continue;
        for (int j=N/p*p;j>=p;j-=p) if (largest[j]==p) {
            // Increasing the residual LCM makes a key larger. A newly reached
            // key is therefore behind us in the descending map traversal.
            vector<double> w(1,1.0);
            for (int m=1;m<=N/j;++m) w.push_back(w.back()/double(j*m));
            for (auto it=layer.begin();it!=layer.end();++it) {
                const Key k=it->first;
                const Row &src=it->second;
                if (int(src.size())<=j) continue;
                Key mkey=join(k,Key(j));
                Row &dest=layer[mkey];
                Row copy;
                if (k==mkey) copy=src;
                const Row &orig=(k==mkey)?copy:src;
                for (int m=1;m*j<int(orig.size());++m)
                    add(dest,orig,m*j,w[m],j%2==0 && m%2==1);
            }
        }
        peak=max(peak,layer.size());
        if (p==1) break;
        // All later lengths have smaller prime factors, so finalize p now.
        Layer next;
        for (const auto &entry:layer) {
            Key k=entry.first;
            while (k%p==0) k/=p;
            const Key factor=entry.first/k;
            require(factor<=Key(N));
            add(next[k],entry.second,0,double(factor),false);
        }
        layer.swap(next);
    }
    require(layer.size()==1 && layer.begin()->first==1);
    cerr << "Peak residual keys " << peak << "\n";
    return move(layer.begin()->second);
}
int main(int argc,char **argv) {
    static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
    require(argc==3);
    int N=atoi(argv[1]);
    require(N>=13 && N<=10000);
    Row lo=solve(N,FE_DOWNWARD);
    Row hi=solve(N,FE_UPWARD);
    require(fesetround(FE_TONEAREST)==0);
    FILE *out=fopen(argv[2],"w");
    require(out!=nullptr);
    fprintf(out,"n,E_low,E_high,O_low,O_high\n");
    for (int n=0;n<=N;++n) {
        Pair a=lo[N-n],b=hi[N-n];
        require(0<=a.odd && a.odd<=b.odd && 0<a.even && a.even<=b.even);
        require(isfinite(b.even) && isfinite(b.odd));
        if (n>=3) require(b.odd < 2*a.even);
        if (n>=4) require(a.odd > b.even);
        fprintf(out,"%d,%.13a,%.13a,%.13a,%.13a\n",n,a.even,b.even,a.odd,b.odd);
    }
    require(fclose(out)==0);
    cout << "Passed with directed rounding through " << N << "\n";
}
