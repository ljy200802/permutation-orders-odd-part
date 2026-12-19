"""Finite bridge for the two permutation order inequalities.
All inequalities are checked with integers. Run without -O.
"""
from array import array
from bisect import bisect_right
from functools import lru_cache
from math import isqrt
from fractions import Fraction
from check_gap import TABLE, log, S, end

D = 10**12
M = 360_000
START = 1800
SECOND = 2040
STOP = 20000
TARGET = 500_000
OLD = 30_000_000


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


@lru_cache(None)
def tv_table():
    table = []
    for z,_ in TABLE:
        _,ll,_,vu,_ = end(Fraction(z,1000))
        h = log(Fraction(S+ll,S+vu))[0]
        table.append((z,10000*h//S))
    return table


def gap(P,a,b,y,table):
    s = 0
    for i,(end,h) in enumerate(table):
        change = h-(table[i+1][1] if i+1<len(table) else 0)
        z = a if change>=0 else b
        count = max(0,bisect_right(P,end*z//1000)-bisect_right(P,y))
        s += change*count
    return s*(D//10000)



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
    B = 10**25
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


def lower(P,data,a,b,y,odd,L,U):
    g,d = data
    # z0,z1,m0,m1,s0,s1,f1 for each largest-prime group.
    groups = {p:[D,D,0,0,0,0,0] for p in P if p>2 or not odd}
    for k in range(2+odd,M+1,1+odd):
        v = groups[g[k]]
        h = d[k]
        l,u = L[k]//h,(U[k]+h-1)//h
        v[0] += l
        v[1] += u
        v[2] += k*l
        v[3] += k*u
        v[4] += k*k*l
        v[5] += k*k*u
        v[6] += k**4*u
    # A separate group for zero through three fixed points.
    groups[1] = [D,D,0,0,0,0,0]
    for k,h in ((1,1),(2,2),(3,6)):
        l,u = L[k]//h,ceil(U[k],h)
        for i,num in enumerate((l,u,k*l,k*u,k*k*l,k*k*u,k**4*u)):
            groups[1][i] += num
    m0=m1=var0=var1=four=bonus=0
    K = max(y,isqrt(6*b))
    for p,(z,Z,m,n,s,t,f) in groups.items():
        lo,hi = m*D//Z,ceil(n*D,z)
        m0 += lo
        m1 += hi
        var0 += max(0,s*D//Z-ceil(hi*hi,D))
        var1 += ceil(t*D,z)-lo*lo//D
        four += ceil(f*D,z)
        if p<=y:
            bonus += ld(z,D)
        elif p<=K:
            F = D+(ceil(lu(D+U[p],D-U[p]),2) if odd else lu(D,D-U[p]))
            bonus += ld(z,F)
    # For p>K all j<p are available unless pj>M.
    # Sum e^(-p^2/b)/(p*(1-e^(-p/b))) over integers p>K.
    r = K+1
    assert r*r<=M
    bonus -= ceil(U[r*r]*D**2,r*(D-U[r])*(D-U[2*r]))
    bonus -= b*U[M]
    sigma = isqrt(ceil(var1,D))+1
    return m0//D,ceil(m1,D),var0//D,sigma,ceil(four,D),bonus


def charge(q,k,b):
    # The price is in [1,q]. Use full price up to 10.
    if k<=10:
        return q*D
    return max(D,min(q*D,b*q*D//(8*k*k)))


def upper(P,a,b,y,L,U):
    fee = lu(7*17*9*13,4*9*5*7)
    stop = min(M,14*b)
    w = U[:stop+1]
    for q in P:
        if q>y:
            break
        k = q
        while k<=stop:
            c = charge(q,k,b)
            if c==D:
                break
            fee += lu(c,D)
            for i in range(k,stop+1,k):
                w[i] = ceil(w[i]*D,c)
            k *= q
    err = 0
    count = 0
    # f is a lower bound for either majorant and p/f >= 1.
    for p in P:
        if p<=y:
            continue
        if p>stop:
            break
        H = lu(D,D-U[p])
        assert H*7 <= D*p
        f = max(D,(D+ld(D+L[p],D-L[p])//2)*84//100)
        if 8*b<=5*p<=17*a:
            count += 1
            f = 95*D//100
        assert f <= p*D
        err += ceil(max(H,ceil(58*H*H,100*f)),p)
        for i in range(p,stop+1,p):
            j = i//p
            if j<=10:
                w[i] = 0
            else:
                tmp = w[i]
                if j<=y:
                    tmp -= L[i]//j
                assert tmp>=0
                w[i] = ceil(tmp*D,f)
    # One attenuated prime costs at most 20/19. Two or more
    # cost at most length/10^6. Integrate (2+t/10^6)*exp(-t/b).
    assert stop==14*b and 15*b<=10**6 and 8*b//5>=2880
    return fee,sum(w[1:])+3*b*U[stop],err+2*b*U[stop],count


def row(P,data,a,b,y):
    L = exponentials(a,False)
    U = exponentials(b,True)
    c,r,e,count = upper(P,a,b,y,L,U)
    costs = (c,r,e)
    arc = medium(P,a,b,L,U)
    result_header = (a,b,y,count,c,r,e,arc)
    result = []
    for odd,table in enumerate((tv_table(),TABLE)):
        if odd and a<SECOND:
            continue
        m,n,v,s,f,bonus = lower(P,data,a,b,y,odd,L,U)
        h = gap(P,a,b,y,table)
        margin = h+bonus-lu(6*s)-sum(costs)
        if odd:
            margin += 66*D//10
        result.append((m,n,v,s,f,bonus,h,margin))
    return result_header,result

def medium(P,a,b,L,U):
    # theta in [1/(2b),1/3000]. Only use primes with p^2>M.
    weights = []
    for p in P:
        if p>6*b:
            break
        if p*p>M:
            Z = D+lu(D,D-U[p])
            weights.append((p,L[p]*D**2//Z**2))
    left = D//(2*b)
    best = 10**20
    # A lower bound for 1-cos via distance to the nearest multiple of 2*pi.
    while left*3000<=D:
        right = ceil(107*left,100)
        total = 0
        for p,w in weights:
            k = p*left//6283180000000
            dist = max(0,min(p*left-k*6283190000000,(k+1)*6283180000000-p*right))
            total += w*dist**2//(5*D**2)
        best = min(best,total)
        left = right
    return best


def blocks():
    a = START
    while a<STOP:
        if a<SECOND:
            b = min(SECOND,a+80)
        elif a<2100:
            b = a+20
        elif a<2300:
            b = a+50
        elif a<2700:
            b = a+100
        else:
            b = min(STOP,a*106//100)
        y = 36 if a<2600 else max(43,isqrt(65*a//100))
        yield a,b,y
        a = b
