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
