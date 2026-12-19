"""Small exact tests for the grouping identity in Section 3.

The coefficients are multiplied by n! throughout. The leftover cycles
are represented by their LCM; their size and sign factor out.
"""
from itertools import product
from math import comb, factorial, lcm

N = 84
PRIMES = (7, 11, 13)
CAPS = (4, 3, 5)


def choices(n, k):
    # Number of ways to place k disjoint cycles of size n on n*k labels.
    return factorial(n*k)//(n**k*factorial(k))


def direct(m, signed):
    # Unrestricted LCM update, without a prime factor decomposition.
    states = {(0,m): 1}
    for p in PRIMES:
        for j in range(1,7):
            if not signed and j % 2 == 0:
                continue
            d = p*j
            result = states.copy()
            for (s,v), count in states.items():
                for k in range(1,(N-s)//d+1):
                    n = s+k*d
                    key = (n,lcm(v,d))
                    ways = comb(n,s)*choices(d,k)*(-1)**((d-1)*k)
                    result[key] = result.get(key,0)+count*ways
            states = result
    out = [0]*(N+1)
    for (n,v),count in states.items():
        out[n] += v*count
    return out


def factorized(m, signed):
    out = [0]*(N+1)
    for caps in product((1,2,4),(1,3),(1,5)):
        coeff = m
        for z,top,q in zip(caps,CAPS,(2,3,5)):
            coeff *= lcm(m,z)//m - (lcm(m,z*q)//m if z < top else 0)
        if not coeff:
            continue
        if signed:
            assert caps[0] >= 2
        allowed = [j for j in range(1,7) if (caps[0]*caps[1]*caps[2])%j == 0
                   and (signed or j%2)]
        seq = [coeff]+[0]*N
        for p in PRIMES:
            # Exp(G_p/p) via the cycle containing the least label.
            col = [1]+[0]*N
            for n in range(1,N+1):
                for j in allowed:
                    d = p*j
                    if d <= n:
                        col[n] += (-1)**(j-1)*factorial(n-1)//factorial(n-d)*col[n-d]
            if m%p:
                col[1:] = [p*t for t in col[1:]]
            seq = [sum(comb(n,k)*col[k]*seq[n-k] for k in range(0,n+1,p))
                   for n in range(N+1)]
        for n,value in enumerate(seq):
            out[n] += value
    return out


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    tests = 0
    for signed in (False,True):
        for initial in (1,3,5,7,9,15,49,77,143,3*5*7*11*13):
            for twos in ((2,4,8) if signed else (1,)):
                m = initial*twos
                assert direct(m,signed) == factorized(m,signed), (m,signed)
                tests += N+1
    print('Exact grouping checks PASS, coefficient comparisons:',tests)
