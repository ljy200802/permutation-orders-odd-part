"""Lower bound on Fourier decay for all angles between 1/3000 and pi."""
from bounds import D, M, START, STOP, primes, lu, ceil, decay

N = 1 << 17


def lower_weight(p):
    assert p*p>M
    # min x/(1-log(1-x))^2, x=exp(-p/X), at an endpoint.
    out = D
    for X in (START,STOP):
        l = decay(ceil(p*D,X))[0]
        r = decay(p*D//X)[1]
        A = D+lu(D,D-r)
        out = min(out,l*D*D//(A*A))
    return out


def chord(t):
    # t/(2N) is a lower bound on distance to Z, no more than 1/2.
    z = min(1400000,3140000*t//(2*N))
    h = z-z**3//(6*10**12)-1 if z else 0
    return 2*h*h//10**6


def main():
    P = primes()
    weights = [(p,lower_weight(p)//10**6) for p in P if 750<p<=15000]
    # k is the nearest integer to N*theta/(2*pi).
    first = (7*N)//(44*3000)
    table = [chord(i) for i in range(N+1)]
    dist = [2*min(i,N-i) for i in range(N)]
    best = 10**18
    for k in range(first,N//2+1):
        total = 0
        for p,w in weights:
            d = dist[(k*p)%N]-p
            if d>0:
                total += w*table[d]
                if total>=26*D:
                    break
        best = min(best,total)
    print('Fourier grid:',first,N//2,'guaranteed exponent x 1000:',best//10**9)
    assert best>=23*D


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    main()
