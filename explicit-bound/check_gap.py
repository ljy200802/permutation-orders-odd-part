"""Rational certificate for the local inequalities and the prime sum.
Python 3.9+, standard library only. All comparisons use exact integers.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial
from itertools import product

# Right endpoints /1000, step heights /10000
TABLE = [
 (1, -7000),(2, -3100),(3, -2850),(5, -2500),(10, -2110),
 (15, -1560),(20, -1260),(25, -900),(30, -700),(40, -460),
 (50, -170),(60, 120),(75, 330),(87, 570),(100, 720),
 (112, 860),(125, 960),(137, 1070),(150, 1140),(175, 1230),
 (200, 1340),(250, 1410),(300, 1480),(350, 1420),(375, 1370),
 (400, 1340),(425, 1290),(450, 1230),(475, 1180),(500, 1140),
 (525, 1100),(550, 1050),(575, 1010),(600, 970),(625, 930),
 (650, 890),(675, 850),(700, 820),(725, 790),(750, 750),
 (775, 725),(800, 690),(850, 630),(900, 580),(950, 540),
 (1000, 490),(1050, 455),(1100, 410),(1150, 380),(1200, 340),
 (1250, 310),(1300, 280),(1350, 260),(1400, 230),(1450, 215),
 (1500, 195),(1550, 175),(1600, 160),(1650, 148),(1700, 135),
 (1750, 123),(1800, 110),(1850, 102),(1900, 90),(1950, 83),
 (2000, 76),(2100, 62),(2200, 50),(2300, 42),(2400, 34),
 (2500, 29),(2600, 22),(2700, 19),(2800, 15),(2900, 13),
 (3000, 10)]
S = 10**14

def down(x):
    return x.numerator*S//x.denominator

def up(x):
    return -down(-x)

@lru_cache(None)
def ex(x):
    # e^x, |x| <= 3. Bound the omitted terms by a geometric series.
    assert abs(x) <= 3
    z = F(1)
    for i in range(28,0,-1):
        z = 1+x*z/i
    err = F(2*3**29, factorial(29))
    return down(z-err), up(z+err)

def base_log(x):
    assert 1 <= x <= 2
    # 2*atanh(y), 0 <= y <= 1/3
    y = (x-1)/(x+1)
    a = down(y)
    b = up(y)
    lo = hi = 0
    u,v = a,b
    for j in range(1,36,2):
        lo += 2*u//j
        hi += (2*v+j-1)//j
        u = u*a*a//(S*S)
        v = (v*b*b+S*S-1)//(S*S)
    # 2*(1/3)^37 / (37*(1-1/9)) < 1/S
    return lo,hi+1

LOG2 = base_log(F(2))
def log(x):
    if x < 1:
        l,h = log(1/x)
        return -h,-l
    k = 0
    while x >= 2:
        x /= 2
        k += 1
    l,h = base_log(x)
    return l+k*LOG2[0],h+k*LOG2[1]

# Polynomials T_j(2v-1) for cos(j theta), v=(1+cos(theta))/2.
T = [[1],[-1,2]]
for k in range(2,7):
    a = [0]*(k+1)
    for i,c in enumerate(T[-1]):
        a[i] -= 2*c
        a[i+1] += 4*c
    for i,c in enumerate(T[-2]):
        a[i] -= c
    T.append(a)
# All degree-6 Bernstein coefficients multiplied by 60.
B = [[sum(c*comb(i,j)*(60//comb(6,j)) for j,c in enumerate(row) if j<=i)
      for i in range(7)] for row in T]
MASKS = [[0,1,2]+([3,6] if three else [])+([4] if four else [])+([5] if five else [])
         for three,four,five in product([0,1],repeat=3)]
def negative(c,depth=0):
    if max(c) <= 0:
        return True
    if c[0]>0 or c[-1]>0 or depth>=11:
        return False
    # de Casteljau at 1/2; multiply both children by 2^6.
    left,right = [],[]
    for j in range(7):
        left.append(c[0] << (6-j))
        right.append(c[-1] << (6-j))
        c = [x+y for x,y in zip(c,c[1:])]
    return negative(left,depth+1) and negative(right[::-1],depth+1)

def test_beta(u, bound):
    # Prove |1+sum e_j z^j/j| <= bound/S on |z|=u/S for all 8 masks.
    if bound<=0:
        return False
    scale = 60*S**6
    v = [scale]+[(-1)**(j-1)*(60//j)*u**j*S**(6-j) for j in range(1,7)]
    limit = 60*(bound*(scale//S))**2
    for mask in MASKS:
        d = [0]*7
        for j in mask:
            for k in mask:
                d[abs(j-k)] += v[j]*v[k]
        coeff = [sum(d[j]*B[j][i] for j in range(7))-limit for i in range(7)]
        if not negative(coeff):
            return False
    return True

@lru_cache(None)
def end(s):
    l,u = ex(-s)
    # L=-log(1-x), V=atanh(x). Endpoint bounds for both functions.
    Ll = -log(F(S-l,S))[1]
    Lu = -log(F(S-u,S))[0]
    Vl = log(F(S+l,S-l))[0]//2
    Vu = (log(F(S+u,S-u))[1]+1)//2
    tail = Lu - sum(u**i//(i*S**(i-1)) for i in range(1,7))
    return u,Ll,Vl,Vu,tail

def cell(a,b,h,depth=0):
    u,_,_,Vu,tail = end(a)
    _,Ll,Vl,_,_ = end(b)
    factor = ex(h)[1]
    bound = ((S+Vl)*S)//factor-tail
    if (S+Ll)*S >= (S+Vu)*factor and test_beta(u,bound):
        return 1
    if depth>=19:
        raise ArithmeticError((a,b,h))
    m = (a+b)/2
    return cell(a,m,h,depth+1)+cell(m,b,h,depth+1)

def main():
    grid = [(F(x,1000),F(y,10000)) for x,y in TABLE]
    assert grid[0] == (F(1,1000),-F(7,10)) and grid[-1][0] == 3
    assert all(a[0]<b[0] for a,b in zip(grid,grid[1:]))
    assert all(h<0 for a,h in grid if a<=F(5,1000))
    count = 0
    total = F(0)
    for i,(a,h) in enumerate(grid):
        if i:
            count += cell(grid[i-1][0],a,h)
        new = grid[i+1][1] if i+1<len(grid) else F(0)
        delta = h-new
        if delta<0:
            assert a<1
            v = 13+F(log(a)[0],S)
            assert v>0
            coeff = 13/v*(1+F(128,100)/v)
        else:
            coeff = 13/(13+max(F(0),F(log(a)[1],S)))
        total += a*delta*coeff
    print('Certified local subintervals:',count)
    print('Lower bound on prime sum / (X/log X), rounded down:',down(total),'/',S)
    assert total > F(98,1000)
    print('PASS')

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    main()
