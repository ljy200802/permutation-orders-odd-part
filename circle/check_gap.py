"""Directed logarithm bounds."""
from fractions import Fraction as F
S = 10**14

def down(x):
    return x.numerator*S//x.denominator

def up(x):
    return -down(-x)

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
