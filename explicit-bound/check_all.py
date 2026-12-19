"""Check numerical endpoints in the proof with rational inequalities."""
from fractions import Fraction as F
from check_gap import log, ex, S, main

def lx(x):
    return F(log(F(x))[0],S)

def ux(x):
    return F(log(F(x))[1],S)

def check():
    X = 700000
    L, H = F('13.458'), F('13.459')
    assert L < lx(X) <= ux(X) < H
    r, R = 52000, 52100
    assert r*H < X < R*L and R < 229**2
    a, b = 2377, 2379
    assert a*a < F('.6')*X*L < F('.6')*X*H < b*b
    z, Z = F('7.77'), F('7.78')
    assert z < lx(a) and ux(b) < Z
    assert F('.69') < lx(2) <= ux(2) < F('.7')
    assert b/z*(1+F('1.28')/z) < 357 and a > 48**2
    assert X**3 > 3200**5 and b < F('.0034')*X
    assert F('.6')*L > 4 and 1+F(b,X) < 2
    assert ex(F(-3))[1]*20 < S
    assert ex(F('.0034'))[1]*100 < 102*S and H/(2*a) < F('.003')
    assert F('1.28')/z < F('.17')
    assert F('1.17')*(1/L+ux(2)) < 1
    assert ex(F(-1))[1]*2 < S
    assert F('1.02')*(1+F(X,a-1)) < 3200
    for d,c in [(3,'1.21'),(8,'1.32'),(32,'1.53')]:
        w = L-ux(d)
        assert L/w*(1+F('1.28')/w) < F(c)
    assert F('.11')/3 < F('.05') and F('.32')/8 < F('.05') and F('1.53')/32 < F('.05')
    assert F('1.21')*F(22,7)**2/8 + F('.05') < F('1.55')
    assert F('1.21')*F(22,7)**2/3 + F('.05') < F('4.1')
    assert F('1.55')*X*R+F('2.2')*X*229 < 57*10**9
    assert 228**2 < r and F('1.55')/L+F('2.2')/228 < 1
    assert 1-F('4.1')/F('2.2')**2 > F('.1')
    u = [357*(Z+F('.7')), (1+Z/F('.69'))*(1+Z)+2*357*(1+Z)/48,
         F(X+1,3200), H+1, F('1.53')*(H/2)**2]
    d = [358,F('4.4')*229,ux(40)+4*H,1]
    for vals, bounds, target in [(u,[583,47,43,3,14],690),(d,[70,194,12,1],277)]:
        assert sum(bounds)==target
        for v,c in zip(vals,bounds):
            assert v*10000 < r*c, (v,c)
        print('Error bound divided by R:',target,'/ 10000')
    assert 980-690-277 > 10 and F(r,1000)>ux(5)
    print('Endpoint checks PASS')

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    main()
    check()
