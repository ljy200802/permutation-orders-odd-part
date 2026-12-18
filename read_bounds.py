"""Read exact hexadecimal intervals from full.cpp and compare them with rational arithmetic."""
from fractions import Fraction as F
from math import lcm, factorial
import csv
from pathlib import Path
import sys

def parse_old(s):
    a,b=map(F,s.strip('[]').split(' +/- '))
    return a-b,a+b


def check(file,old=None):
    with open(file,encoding='ascii') as f:
        rows = csv.reader(f)
        assert next(rows)==['n','E_low','E_high','O_low','O_high']
        results=[]
        for n,row in enumerate(rows):
            assert int(row[0]) == n
            a,b,c,d = (F(float.fromhex(s)) for s in row[1:])
            assert 0<a<=b and 0<=c<=d
            if n>=3:
                assert d<2*a
            if n>=4:
                assert c>b
            results.append((a,b,c,d))
    N=len(results)-1
    assert N>=40
    print('Full-order inequalities passed through',N)
    ratios=[(c/b,d/a) for a,b,c,d in results]
    assert all(ratios[13][0]>ratios[n][1] for n in range(3,N+1) if n!=13)
    print('Unique maximum for 3 <= n <=',N,'at n=13')
    near=min(range(4,N+1),key=lambda n: ratios[n][0])
    if N == 4096:
        assert near == 4096
        assert all(ratios[near][1] < ratios[j][0] for j in range(4,N))
        assert F('1.00013677607') < ratios[near][0] <= ratios[near][1] < F('1.00013677608')
        assert max(hi-lo for lo,hi in ratios) < F('0.000000000009')
    for j in sorted({13,near,N} | {k for k in [1000,2000,3000,4000] if k<=N}):
        lo,hi = ratios[j]
        print('n',j,'O/E in',lo,hi,'approx',float((lo+hi)/2))
    print('Smallest certified lower bound above 1 at',near, 'by more than',
          ((ratios[near][0]-1)*10**12)//1,'trillionths')
    states=[{1:(1,1)}]
    for n in range(41):
        if n:
            now={}
            f=1
            for length in range(1,n+1):
                for key,(x,y) in states[n-length].items():
                    j=lcm(length,key)
                    xx,yy=now.get(j,(0,0))
                    now[j]=(xx+f*x,yy+f*y*(-1)**(length-1))
                f*=n-length
            states.append(now)
        ev,od=(F(sum(k*(x+s*y) for k,(x,y) in states[n].items()),2*factorial(n)) for s in (1,-1))
        a,b,c,d=results[n]
        assert a<=ev<=b and c<=od<=d
    print('Exact integer cross-check for 0..40 passed.')
    if old:
        with open(old,encoding='utf-8') as f:
            r=csv.reader(f)
            next(r)
            for n,row in enumerate(r,3):
                assert int(row[0])==n
                t,u=parse_old(row[1])
                l,h=parse_old(row[2])
                a,b,c,d=results[n]
                assert a<=(u+h)/2 and b>=(t+l)/2
                assert c<=(u-l)/2 and d>=(t-h)/2
            assert n==1000
        print('Independent interval cross-check for 3..1000 passed.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O.')
    file=sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name('full-4096.csv')
    check(file,sys.argv[2] if len(sys.argv)>2 else None)
