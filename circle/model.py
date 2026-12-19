"""Finite bridge for the two permutation order inequalities.
All inequalities are checked with integers. Run without -O.
"""
from array import array
from functools import lru_cache
from math import isqrt
from fractions import Fraction
from check_gap import log, S

D = 10**12
M = 50_000
def ceil(a,b):
    assert b > 0
    return -(-a//b)


@lru_cache(None)
def decay(k):
    # Enclose D*exp(-k/D), using the binomial and reciprocal bounds.
    assert 0 <= k < D*100
    P = 1 << 144
    h = D << 54
    l,u = (h-k)*P//h, ceil(h*P,h+k)
    for _ in range(54):
        l,u = l*l//P, ceil(u*u,P)
    return l*D//P, ceil(u*D,P)


def ld(a,b=1):
    return log(Fraction(a,b))[0]*D//S


def lu(a,b=1):
    return ceil(log(Fraction(a,b))[1]*D,S)


def primes():
    t = bytearray([1])*(M+1)
    t[:2] = bytes(2)
    for p in range(2,isqrt(M)+1):
        if t[p]:
            t[p*p::p] = bytes((M-p*p)//p+1)
    return array('I',(i for i in range(M+1) if t[i]))


def factor_data(P):
    greatest = array('I',[1])*(M+1)
    denom = array('I',[1])*(M+1)
    for p in P:
        for i in range(p,M+1,p):
            greatest[i] = p
            denom[i] = i//p
        power = p*p
        while power<=M:
            for i in range(power,M+1,power):
                denom[i] = i//power
            power *= p
    return greatest,denom


def exponentials(X,top):
    # Powers of exp(-1/X), rounded in one direction at every multiplication.
    # Use a finer precision for the step than for the returned powers.
    B = 10**50
    h = X << 60
    z = ceil(h*B,h+1) if top else (h-1)*B//h
    e = B-1 if top else 0
    for _ in range(60):
        z = (z*z+e)//B
    result = array('Q',[D])
    u = B
    div = B//D
    c = div-1 if top else 0
    for _ in range(M):
        u = (u*z+e)//B
        result.append((u+c)//div)
    return result


def lower(P,data,a,b,odd,L,U):
    g,d = data
    # z0,z1,m0,m1,s0,s1,f1 for each largest-prime group.
    groups = {p:[D,D,0,0,0,0,0] for p in P if p>2 or not odd}
    def add(v,k,h):
        l,u=L[k]//h,ceil(U[k],h)
        v[0] += l
        v[1] += u
        v[2] += k*l
        v[3] += k*u
        v[4] += k*k*l
        v[5] += k*k*u
        v[6] += k**4*u
    for k in range(2+odd,M+1,1+odd):
        p=g[k]
        v=groups[p]
        add(v,k,d[k])
        if p*p>M: continue
        if k==p:
            add(v,2*p,2*p)
            add(v,3*p,6*p*p)
        else:
            for r,h in [(1,p),(2,2*p*p),(3,6*p**3)]:
                if k+r*p<=M:
                    add(v,k+r*p,h*d[k])
    # A separate group for zero through three fixed points.
    groups[1] = [D,D,0,0,0,0,0]
    for k,h in ((1,1),(2,2),(3,6)):
        l,u = L[k]//h,ceil(U[k],h)
        for i,num in enumerate((l,u,k*l,k*u,k*k*l,k*k*u,k**4*u)):
            groups[1][i] += num
    m0=m1=var0=var1=four=bonus=0

    for p,(z,Z,m,n,s,t,f) in groups.items():
        lo,hi = m*D//Z,ceil(n*D,z)
        m0 += lo
        m1 += hi
        var0 += max(0,s*D//Z-ceil(hi*hi,D))
        var1 += ceil(t*D,z)-lo*lo//D
        four += ceil(f*D,z)
        if a==b:
            bonus += ld(z,D)
    sigma = isqrt(ceil(var1,D))+1
    return m0//D,ceil(m1,D),var0//D,sigma,ceil(four,D),bonus
