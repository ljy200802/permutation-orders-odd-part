"""Integer certificate for M=105. Run with Python 3.9+ (no third-party packages)."""
from math import gcd, lcm, factorial, isqrt, prod
from fractions import Fraction as F

PRIMES = (3, 5, 7)
DIV = (1, 3, 5, 7, 15, 21, 35, 105)
M = 105
S = 1 << 96
N = 16384
L = 10500
MU = {d: prod(-1 for p in PRIMES if d % p == 0) for d in DIV}
PHI = {d: sum(gcd(i, d) == 1 for i in range(d)) for d in DIV}
W = {q: (M // q) * MU[q] * PHI[q] for q in DIV}
RATIO = F(379472592, 216188261)
LOW = -F(1622686739644324,897180356953125)
HIGH = F(1832186672,843908625)


def restricted(q, r, sign):
    # Length j is admissible iff gcd(j,q)=1 and (r=0 or r does not divide j).
    # sign=+1 gives ordinary coefficients. With sign=-1 we replace x by -x,
    # giving each cycle weight -1, then undo that substitution at the end.
    # Each table stores sums of already computed integers by residue class.
    tables = []
    for d in DIV:
        if q % d == 0:
            tables.append((d, sign * MU[d], [S]+[0]*(d-1)))
            if r and r*d < N:
                tables.append((r*d, -sign * MU[d], [S]+[0]*(r*d-1)))
    a = [S]
    for n in range(1, N):
        t = 0
        for d, c, tab in tables:
            t += c * tab[n % d]
        v = t // n
        a.append(v)
        for d, c, tab in tables:
            tab[n % d] += v
    if sign < 0:
        for n in range(1,N,2):
            a[n] = -a[n]
    return a


def sums(sign):
    full = [0] * N
    raw = {}
    for q in DIV:
        base = raw[q] = restricted(q, 0, sign)
        values = base.copy()
        r = 2
        while r < N:
            skip = restricted(q, r, sign)
            for n in range(r, N):
                values[n] += (r//2) * (base[n] - skip[n])
            r *= 2
        for n, v in enumerate(values):
            full[n] += W[q]*v
    return full, raw


def ceil_sqrt(x):
    s = isqrt(x)
    return s + int(s*s < x)


def bound_odd_coefficients(raw):
    # a_m(n) = normalized signed mean of gcd(m,ord)/m, m dividing 105.
    for m in DIV:
        for n in range(2,L):
            value = sum(W[q]*raw[q][n] for q in DIV if m % q == 0)
            e = sum(abs(W[q]) for q in DIV if m % q == 0)*n
            assert 100*n*(abs(value)+e)**2 < 81*(M*S)**2, (m,n)
            if (m,n) != (105,31):
                assert m*(value-e)*LOW.denominator > LOW.numerator*M*S
            if (m,n) != (105,22):
                assert m*(value+e)*HIGH.denominator < HIGH.numerator*M*S
    assert LOW < -1 and HIGH > 1 and 81*M*M < 100*L
    # P_i is a signed coefficient prefix sum before n=L, after x -> -x.
    # U[q] is an upper bound in units 1/S for sqrt(phi(q))*||P||.
    total = 0
    for q in DIV[1:]:
        prefix = [0]*q
        for n in range(L):
            prefix[n % q] += (-1)**n * raw[q][n]
        e = L*L  # in each coordinate, sum of rounding errors is less than L^2 units
        U = ceil_sqrt(PHI[q] * sum((abs(x)+e)**2 for x in prefix))
        total += abs(W[q])*U
        print('q',q,'sqrt(phi)*norm upper (rounded up to 0.001)',(1000*U+S-1)//S,'/1000')
    # total/(M*S*sqrt(L)) < 86/100
    assert 10000*total**2 < 86**2 * M**2 * S**2 * L
    print('Weighted prefix bound < 0.86 and all small coefficients bounded.')


def direct(T,D,raw,err):
    # Independent, exact recursion by the cycle containing label 1.
    rows = [{1: (1,1)}]
    for n in range(1,41):
        row = {}
        mult = 1
        for j in range(1,n+1):
            for d,(x,y) in rows[n-j].items():
                k = lcm(d,j)
                a,b = row.get(k,(0,0))
                row[k] = (a+mult*x,b+(-1)**(j-1)*mult*y)
            mult *= n-j
        rows.append(row)
        for idx,values in enumerate((T,D)):
            num = sum((d & -d)*gcd(d,M)*v[idx] for d,v in row.items())
            assert abs(num*S-values[n]*factorial(n)) <= err*factorial(n)
        ga = sum(gcd(d,M)*v[1] for d,v in row.items())
        assert abs(ga*S-sum(W[q]*raw[q][n] for q in DIV)*factorial(n)) <= 585*n*factorial(n)
        if n in (3,5,7):
            m = {3:1,5:3,7:15}[n]
            even, odd = [sum((d & -d)*gcd(d,m)*(x+s*y)//2 for d,(x,y) in row.items())
                         for s in (1,-1)]
            assert odd == 2*even if n == 3 else odd > 2*even
            print('Missing prime',n,'ratio',F(odd,even))
        if n == 12:
            even, odd = [sum((d & -d)*gcd(d,M)*(x+s*y)//2 for d,(x,y) in row.items())
                         for s in (1,-1)]
            assert F(odd,even) == RATIO
            print('n = 12, exact sums',even,odd,'ratio',RATIO)
        if n in (3,11,14,22,31):
            print('n =',n,'odd-factor signed mean',F(ga,factorial(n)))
        if n == 14:
            assert F(ga,factorial(n)) == -F(90712,99225)
        if n == 22:
            assert F(ga,factorial(n)) == HIGH
        if n == 31:
            assert F(ga,factorial(n)) == LOW
    print('Independent check n=1..40 passed.')


def main():
    assert sum(abs(w) for w in W.values()) == 585
    T,_ = sums(1)
    D,raw = sums(-1)
    # Each individual coefficient has error <= n/S. Total accumulated error <= err/S.
    err = 585*2*N*N
    assert err * 10**16 < S
    bound_odd_coefficients(raw)
    direct(T,D,raw,err)
    a,b = RATIO.numerator, RATIO.denominator
    assert F(a-b,a+b) > F(27,100)
    for n in range(3,N):
        assert T[n]+D[n] > 2*err
        if n != 12:
            assert (a-b)*T[n]+(a+b)*D[n] > 2*a*err, n
    assert sum(T)-N*err > 13*N*M*S
    print('Prefix average divided by 105 > 13.')
    print('Strict maximum verified for 3 <= n <',N)
    print('All assertions passed.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O so that all assertions are active.')
    main()
