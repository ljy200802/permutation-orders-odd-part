// Downward dyadic bounds for the two positive coefficient sequences.
// Build with a C++17 compiler, e.g. cl /O2 /EHsc /std:c++17 lower.cpp
#include <algorithm>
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
using namespace std;
using Key = uint64_t;
struct Dyad {
    uint32_t a=0;
    int e=-10000; // denotes a * 2^e. Zero is handled separately.
};
using Row = vector<Dyad>; // index i represents degree N-i
using Layer = map<Key,Row,greater<Key>>;

static void require(bool ok) {
    if (!ok) throw runtime_error("check failed");
}
static Key join(Key a, Key b) {
    Key t=b/gcd(a,b);
    require(a <= numeric_limits<Key>::max()/t);
    return a*t;
}

constexpr int N=14882;
constexpr Key UNIT=Key(1)<<30;

static Dyad integer(Key k) {
    require(k>0 && k<=UNIT);
    int e=0;
    while(k<UNIT) { k*=2; --e; }
    return {uint32_t(k),e};
}

static Dyad divide(Dyad x,Key d) {
    require(d>=1 && d<=3000 && x.a>=UNIT);
    Key a=x.a;
    while (a<UNIT*d) { a*=2; --x.e; }
    return {uint32_t(a/d),x.e};
}

// Every positive mantissa is in [2^30,2^31). All shifts round down.
static void add(Row &to,const Row &from,int shift,Dyad weight) {
    const int n=int(from.size())-shift;
    if (int(to.size())<n) to.resize(n);
    for(int i=0;i<n;++i) {
        const Dyad x=from[i+shift];
        if(!x.a) continue;
        const Key product=Key(x.a)*weight.a;
        const int cut=(product>=(Key(1)<<61)) ? 31 : 30;
        uint32_t a=uint32_t(product>>cut);
        int e=x.e+weight.e+cut;
        Dyad &v=to[i];
        if(v.a) {
            if(e<v.e) { swap(a,v.a); swap(e,v.e); }
            const int diff=e-v.e;
            if(diff<31) a+=v.a>>diff;
            if(a>=2*UNIT) { a>>=1; ++e; }
        }
        v={a,e};
    }
}

static Row solve(bool odd) {
    vector<int> largest(N+1,1);
    for (int p=2;p<=N;++p) if (largest[p]==1)
        for (int j=p;j<=N;j+=p) largest[j]=p;
    Layer layer;
    layer[1].resize(N+1);
    layer[1][N]=integer(1);
    size_t peak=0;
    for (int p=N;p>=1;--p) {
        if (largest[p]!=p || (odd && p==2)) continue;
        for (int j=N/p*p;j>=p;j-=p) if (largest[j]==p && (!odd || j%2)) {
            if (j>3000) continue;
            Key k=j;
            if (p>1) {
                Key pp=1;
                while (k%p==0) { k/=p; pp*=p; }
                Key cap=1;
                if (odd) cap=(p>13 ? 9*5*7*11*13 : (p>7 ? 27*25*49 : 81*125));
                k=pp*gcd(k,cap);
            }
            const int limit=min(10,3000/j);
            vector<Dyad> w(1,integer(1));
            for (int m=1;m<=limit;++m) w.push_back(divide(w.back(),j*m));
            for (auto it=layer.begin();it!=layer.end();++it) {
                const Key from=it->first;
                const Row &src=it->second;
                if (int(src.size())<=j) continue;
                Key key=join(from,k);
                Row &dest=layer[key];
                Row copy;
                if (from==key) copy=src;
                const Row &orig=(from==key)?copy:src;
                for (int m=1;m<=limit && m*j<int(orig.size());++m)
                    add(dest,orig,m*j,w[m]);
            }
        }
        peak=max(peak,layer.size());
        if (p==1) break;
        Layer next;
        for (const auto &entry:layer) {
            Key k=entry.first;
            while (k%p==0) k/=p;
            const Key factor=entry.first/k;
            require(factor<=Key(N));
            add(next[k],entry.second,0,integer(factor));
        }
        layer.swap(next);
    }
    require(layer.size()==1 && layer.begin()->first==1);
    cerr << "Peak residual keys " << peak << "\n";
    return move(layer.begin()->second);
}

int main(int argc,char **argv) {
    require(argc==2);
    Row v=solve(true), t=solve(false);
    FILE *out=fopen(argv[1],"w");
    require(out!=nullptr);
    fprintf(out,"n,V_mantissa,V_exponent,T_mantissa,T_exponent\n");
    for (int n=0;n<=N;++n) {
        const auto a=v[N-n], b=t[N-n];
        require(a.a>=UNIT && b.a>=UNIT && a.a<2*UNIT && b.a<2*UNIT);
        fprintf(out,"%d,%u,%d,%u,%d\n",n,unsigned(a.a),a.e,unsigned(b.a),b.e);
    }
    require(fclose(out)==0);
}
