"""Cross-check the step table with integer bisection and Sturm's theorem.
Only the table is shared with the first implementation. Python 3.9+.
"""
from functools import lru_cache
from math import gcd
from check_gap import TABLE

D = 10**13
P = 2**192


@lru_cache(None)
def exponential(t):
    # Enclose P*exp(t/D). For z=t/(D*2^72), use 1+z <= exp(z) <= 1/(1-z).
    m = D << 72
    assert abs(t) < m
    lo, hi = P*(m+t)//m, (P*m+m-t-1)//(m-t)
    for _ in range(72):
        lo, hi = lo*lo//P, (hi*hi+P-1)//P
    return lo, hi


@lru_cache(None)
def logarithm(a, b):
    # Return integer bounds for D*log(a/b).
    assert a > 0 and b > 0
    lo, hi = -16*D, 16*D
    assert exponential(lo)[1]*b < a*P < exponential(hi)[0]*b
    while hi-lo > 1:
        mid = (lo+hi)//2
        x, y = exponential(mid)
        if y*b <= a*P:
            lo = mid
        elif x*b >= a*P:
            hi = mid
        else:
            # An unresolved comparison, e.g. log(1), needs two more tests.
            assert exponential(mid-1)[1]*b < a*P < exponential(mid+1)[0]*b
            return mid-1, mid+1
    return lo, hi


def reduce_poly(p):
    while p and not p[-1]:
        p.pop()
    if not p:
        return []
    g = gcd(*p)
    return [a//g for a in p]


def strict_negative(p):
    # Sturm variations at -1 and +1. Only positive rescalings are used.
    p = reduce_poly(p)
    if not p or sum(p) >= 0 or sum(p[::2])-sum(p[1::2]) >= 0:
        return False
    seq = [p]
    q = reduce_poly([i*p[i] for i in range(1, len(p))])
    while q:
        seq.append(q)
        while len(p) >= len(q):
            scale = abs(q[-1])
            t = p[-1] if q[-1] > 0 else -p[-1]
            r = [0]*(len(p)-len(q)) + q
            p = reduce_poly([scale*a-t*b for a,b in zip(p,r)])
        p, q = q, [-a for a in p]

    def variations(x):
        vals = [sum(a*x**i for i,a in enumerate(poly)) for poly in seq]
        signs = [v > 0 for v in vals if v]
        return sum(a != b for a,b in zip(signs,signs[1:]))
    return variations(-1) == variations(1)


def modulus(r, limit):
    if limit <= 0:
        return False
    # Evaluate each polynomial by Horner at (r/D)*(c+i*sin(theta)).
    # Store A(c)+i*sin(theta)*B(c), with common scale 2520*D^10.
    for cap in (2,4,8):
        for three in (1,3,9):
            for odd in (1,5,7,35):
                m = cap*three*odd
                a, b = [0]*12, [0]*12
                for j in range(10, -1, -1):
                    ca, cb = [0]+a[:-1], [0]+b[:-1]
                    c2b = [0,0]+b[:-2]
                    a, b = ([r*(ca[i]-b[i]+c2b[i]) for i in range(12)],
                            [r*(a[i]+cb[i]) for i in range(12)])
                    if j == 0 or m % j == 0:
                        c = 2520 if j == 0 else (2520//j)*(1 if j%2 else -1)
                        a[0] += c*D**(10-j)
                p = [0]*25
                for i in range(12):
                    for j in range(12):
                        p[i+j] += a[i]*a[j]+b[i]*b[j]
                        p[i+j+2] -= b[i]*b[j]
                p[0] -= (2520*limit*D**9)**2
                assert not any(p[11:])
                if not strict_negative(p):
                    return False
    return True


@lru_cache(None)
def values(s):
    l,h = exponential(-s)
    x,y = l*D//P, (h*D+P-1)//P
    low = D + logarithm(D,D-x)[0]
    high = D + logarithm(D,D-y)[1]
    v = D + logarithm(D+x,D-x)[0]//2
    w = D + (logarithm(D+y,D-y)[1]+1)//2
    tail = high-D-sum(y**k//(k*D**(k-1)) for k in range(1,11))
    return y,low,v,w,tail


def verify(a,b,h):
    r,_,_,w,tail = values(a)
    _,low,v,_,_ = values(b)
    t = exponential(h)[1]
    if low*P > w*t and modulus(r,v*P//t-tail):
        return 1
    mid = (a+b)//2
    assert a < mid < b
    return verify(a,mid,h)+verify(mid,b,h)


def main():
    assert TABLE[0] == (1,-7000) and TABLE[-1][0] == 3000

    count = 0
    for i,(x,w) in enumerate(TABLE):
        if i:
            a = TABLE[i-1][0]
            assert x > a
            count += verify(a*D//1000,x*D//1000,w*D//10000)
    print('Sturm check PASS, subintervals:',count)

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    main()
