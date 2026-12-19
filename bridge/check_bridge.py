"""Finite bridge for the two permutation order inequalities.
All inequalities are checked with integers. Run without -O.
"""
import csv
from pathlib import Path
from array import array
from bisect import bisect_right
from functools import lru_cache
from math import isqrt, lcm, gcd
from fractions import Fraction
from check_gap import TABLE, log, S, end

D = 10**12
J = 178
M = 36_000_000
START = 16000
SECOND = 17900
STOP = 1200000
TARGET = 30_000_000
OLD = 57_000_000_000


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


# t grid with ratio about 1.004. Its last point exceeds 30.
grid = [D//10000]
while grid[-1] <= 30*D:
    grid.append(ceil(grid[-1]*251,250))


@lru_cache(None)
def moments(k,upper):
    x = decay(k)[int(upper)]
    vals = [[D,0,0,0],[D,0,0,0]]
    u = D
    for j in range(1,J+1):
        u = ceil(x*u,D) if upper else x*u//D
        if not u:
            break
        w = ceil(u,j) if upper else u//j
        for row in vals[:1+j%2]:
            row[0] += w
            row[1] += u
            row[2] += u*j
            row[3] += u*j*j
    return vals


@lru_cache(None)
def analytic(k):
    x = decay(k)[1]
    H = lu(D,D-x)
    assert H < D*10
    # x^(J+1) bounded by binary powering with upward rounding.
    r = D
    j = J+1
    u = x
    while j:
        if j%2:
            r = ceil(r*u,D)
        u = ceil(u*u,D)
        j //= 2
    loss = ceil(r*D,(J+1)*(D-x))
    return H,loss


def stats(P,a,b,y):
    assert y>=J and 30*b<=M and (y+1)*D >= grid[0]*b
    # Counts grouped by t=p/b. Gaps between groups are half-open.
    i = bisect_right(P,y)
    totals = [[0]*5 for _ in range(2)]
    repeat = tail = 0
    for l,r in zip(grid,grid[1:]):
        j = bisect_right(P,min(30*b,r*b//D))
        if j<=i:
            continue
        count = j-i
        hi = ceil(r*b,a)
        if a!=b and hi<grid[-1]:
            hi = grid[bisect_right(grid,hi)]
        assert l*b < P[i]*D and P[j-1]*D <= hi*a
        # For large upper endpoints the lower exponential bound can be set to zero.
        lows = moments(hi,False) if hi<30*D else [[D,0,0,0]]*2
        ups = moments(l,True)
        H,loss = analytic(l)
        assert 30*H <= D*P[i]   # H/p <= 1/30
        repeat += count*ceil(max(H,ceil(52*H*H,100*D)),P[i])
        tail += count*loss
        for row,v,w in zip(totals,lows,ups):
            # Bounds for mean, variance, and the raw third moment, in units X.
            low = l*v[1]//w[0]
            high = ceil(hi*w[1],v[0])
            varlow = max(0,l*l*v[2]//(w[0]*D)-ceil(high**2,D))
            varhigh = ceil(hi**2*w[2],v[0]*D)-low**2//D
            third = ceil(hi**3*w[3],v[0]*D**2)
            for k,num in enumerate((low,high,varlow,varhigh,third)):
                row[k] += num*count
        i = j
    assert i==bisect_right(P,30*b)
    # For p>30b, moments of orders 1,2,3 together are each bounded by 1.
    # The omitted log loss and repeat error are each bounded by 1 as well.
    for row in totals:
        for h in (1,3,4):
            row[h] += D
    return totals,repeat+D,tail+D


def window(rows):
    # Probability of -d < (K-n)/X <= 0, via Berry--Esseen.
    for d in range(1,600):
        for _,_,v,w,t in rows:
            if v<=0:
                return None
            sl,su = isqrt(v*D),isqrt(w*D)+1
            if d*d*D >= 6*v:
                break
            normal = 39*d*D*D*(6*v-d*d*D)//(100*su*6*v)
            err = ceil(112*t*D**2,100*v*sl)
            if normal-err < D//1000:
                break
        else:
            return d
    return None



def residual(P,y,b):
    C = lcm(*range(1,y+1))
    if y*y >= 7*b:
        # Bound small lengths by the harmonic sum plus prime power excess.
        small = lu(b+1)
        for q in P:
            if q>y:
                break
            power = q
            while q*power<=y:
                power *= q
            k = q*power
            while k<=y*y:
                small += ceil(D+lu(y*y,k),power)
                k *= q
        return small+b*decay(7*D)[1],lu(C*16)
    stop = 10*b
    t = bytearray([1])*(stop+1)
    for i in range(bisect_right(P,y),bisect_right(P,stop)):
        p = P[i]
        t[p:min(stop+1,p*(y+1)):p] = bytes(min(y,stop//p))
    # Upper Riemann bound for the exponential on short blocks.
    total = 0
    step = max(1,b//500)
    for a in range(1,stop+1,step):
        e = decay(a*D//b)[1]
        total += sum(ceil(e,gcd(C,j)) for j in range(a,min(stop+1,a+step)) if t[j])
    return total+b*decay(10*D)[1], lu(C*16)


def run(P,a,b,y):
    rows,r,t = stats(P,a,b,y)
    if a<SECOND:
        rows = rows[:1]
    d = window(rows)
    assert d is not None, (a,b,y)
    ht = gap(P,a,b,y,tv_table())
    hv = gap(P,a,b,y,TABLE) if a>=SECOND else None
    res,c = residual(P,y,b)
    nmax = min(OLD,ceil(b*max(row[1] for row in rows),D))
    cost = lu(1000*(nmax+1))
    debit = c+res+r+t+cost+d*D
    return [a,b,y,len(rows),d,nmax,ht,hv,c,res,r,t,cost,ht-debit,
            hv-debit if hv is not None else None]


def blocks():
    a = START
    while a<STOP:
        if a<SECOND:
            b = min(SECOND,a+475)
        elif a<18500:
            b = a+100
        elif a<20000:
            b = a+300
        elif a<23000:
            b = a+600
        elif a<28000:
            b = a+1250
        elif a<30000:
            b = 30000
        elif a<32000:
            b = a+1000
        elif a<34000:
            b = 34000
        elif a<40000:
            b = a+3000
        else:
            b = min(STOP,a*115//100)
        if a<20000:
            y = 178
        elif a<23000:
            y = 190
        elif a<28000:
            y = 210
        elif a<40000:
            y = 250
        elif a<125000:
            y = isqrt(2*b)
        else:
            y = isqrt(7*b)+1
        yield a,b,y
        a = b


def main(write_report=False):
    from check_gap import main as certify_local
    certify_local()
    assert decay(3*D)[1]*20 < D and 2*M*30**3 < 20**10
    assert 2*(STOP+1) < 20**10
    P = primes()
    assert len(P)>0
    assert 2*39**2*22 < 7*100**2
    intervals = list(blocks())
    old_a,old_y = START,J
    all_rows = []
    for a,b,y in intervals:
        assert old_a==a<b<=STOP and old_y<=y
        if a in (START,SECOND):
            i = int(a==SECOND)
            m = stats(P,a,a,y)[0][i][1]
            print('Initial mean upper',i,ceil(m*a,D),flush=True)
            assert m*a <= TARGET*D
        row = run(P,a,b,y)
        assert row[-2] > 77*D
        if a>=SECOND:
            assert row[-1] > 4*D
        all_rows.append(row)
        old_a,old_y = b,y
    assert old_a==STOP and any(x==SECOND for x,_,_ in intervals)
    for low,*_ in stats(P,STOP,STOP,old_y)[0]:
        print('Final mean lower',low*STOP//D)
        assert low*STOP >= OLD*D
    for i in (-2,-1):
        val = min(row[i] for row in all_rows if row[i] is not None)
        print('Margin lower bound',100*val//D,'/100')
    header = ['a','b','y','models','d','n_upper','gap_TV','gap_VS','log_16C',
              'residual','repeat','truncation','log_cost','margin_TV','margin_VS']
    report = Path(__file__).with_name('intervals.csv')
    def decimal(v):
        if v is None:
            return ""
        return f'{v//D}.{v%D:012d}'
    results = [[str(v) for v in row[:6]]+[decimal(v) for v in row[6:]] for row in all_rows]
    if write_report:
        with report.open('w',encoding='ascii',newline='') as f:
            csv.writer(f,lineterminator='\n').writerows([header]+results)
    with report.open(encoding='ascii',newline='') as f:
        assert list(csv.reader(f)) == [header]+results
    print('PASS',len(all_rows),'intervals and all report entries')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--write-report',action='store_true')
    main(parser.parse_args().write_report)
