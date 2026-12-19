"""Rational certificate for the local inequalities.
Python 3.9+, standard library only. All comparisons use exact integers.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial
from itertools import product

# Right endpoints /1000, step heights /10000
TABLE = [
 (1, -7000),(2, -2610),(3, -2191),(4, -1909),(5, -1691),
 (6, -1510),(7, -1355),(8, -1218),(9, -1096),(10, -984),
 (12, -882),(14, -701),(16, -540),(18, -395),(20, -264),
 (23, -146),(26, 13),(30, 146),(35, 302),(40, 469),
 (45, 615),(50, 743),(55, 855),(60, 953),(65, 1039),
 (70, 1116),(75, 1184),(80, 1244),(85, 1298),(90, 1347),
 (95, 1390),(100, 1428),(110, 1463),(120, 1521),(130, 1567),
 (140, 1604),(150, 1632),(160, 1654),(170, 1670),(180, 1682),
 (190, 1690),(200, 1694),(220, 1693),(240, 1684),(260, 1669),
 (280, 1652),(300, 1629),(320, 1599),(340, 1558),(360, 1506),
 (380, 1455),(400, 1406),(420, 1358),(440, 1312),(460, 1267),
 (480, 1223),(500, 1181),(520, 1141),(540, 1102),(560, 1064),
 (580, 1027),(600, 992),(620, 957),(640, 924),(660, 892),
 (680, 861),(700, 831),(720, 803),(740, 775),(760, 748),
 (780, 721),(800, 696),(825, 666),(850, 637),(875, 609),
 (900, 582),(925, 556),(950, 532),(975, 509),(1000, 487),
 (1025, 466),(1050, 446),(1075, 427),(1100, 408),(1125, 390),
 (1150, 373),(1175, 357),(1200, 341),(1250, 312),(1300, 285),
 (1350, 260),(1400, 238),(1450, 217),(1500, 198),(1550, 180),
 (1600, 164),(1650, 150),(1700, 136),(1750, 124),(1800, 113),
 (1850, 103),(1900, 93),(1950, 85),(2000, 77),(2100, 64),
 (2200, 52),(2300, 43),(2400, 35),(2500, 29),(2600, 24),
 (2700, 19),(2800, 16),(2900, 13),(3000, 10)]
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
for k in range(2,11):
    a = [0]*(k+1)
    for i,c in enumerate(T[-1]):
        a[i] -= 2*c
        a[i+1] += 4*c
    for i,c in enumerate(T[-2]):
        a[i] -= c
    T.append(a)
# All degree-10 Bernstein coefficients multiplied by 2520.
B = [[sum(c*comb(i,j)*(2520//comb(10,j)) for j,c in enumerate(row) if j<=i)
      for i in range(11)] for row in T]
MASKS = [[0]+[j for j in range(1,11) if (a*b*c*d)%j==0]
         for a,b,c,d in product((2,4,8),(1,3,9),(1,5),(1,7))]
def negative(c,depth=0):
    if max(c) <= 0:
        return True
    if c[0]>0 or c[-1]>0 or depth>=11:
        return False
    # de Casteljau at 1/2; multiply both children by 2^10.
    left,right = [],[]
    for j in range(11):
        left.append(c[0] << (10-j))
        right.append(c[-1] << (10-j))
        c = [x+y for x,y in zip(c,c[1:])]
    return negative(left,depth+1) and negative(right[::-1],depth+1)

def test_beta(u, bound):
    # Prove |1+sum e_j z^j/j| <= bound/S on |z|=u/S for all 36 masks.
    if bound<=0:
        return False
    scale = 2520*S**10
    v = [scale]+[(-1)**(j-1)*(2520//j)*u**j*S**(10-j) for j in range(1,11)]
    limit = 2520*(bound*(scale//S))**2
    for mask in MASKS:
        d = [0]*11
        for j in mask:
            for k in mask:
                d[abs(j-k)] += v[j]*v[k]
        coeff = [sum(d[j]*B[j][i] for j in range(11))-limit for i in range(11)]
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
    tail = Lu - sum(u**i//(i*S**(i-1)) for i in range(1,11))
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
    assert len(MASKS)==36
    count = sum(cell(grid[i-1][0],a,h) for i,(a,h) in enumerate(grid) if i)
    print('Bernstein PASS, subintervals:',count)

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    main()
