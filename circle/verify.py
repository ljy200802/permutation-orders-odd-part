from functools import lru_cache
import numpy as np
from phase import PS, D, B, S, M, lu, ceil, decay, cosine, sum_exp, exp_bound, exponentials, integral
from model import lower, factor_data
from fractions import Fraction as F

DATA = factor_data(PS)

@lru_cache(None)
def moments(a,b,odd):
    return lower(PS,DATA,a,b,odd,exponentials(a,False),exponentials(b,True))


def middle():
    total=0
    for i in range(140,800):
        t=F(i,100)
        d=t*t*(F(1,2)-F(22,24)*min(t*t/81,F(1,4)))
        total+=decay(int(d*D))[1]
    return F(14,10)-F(14,10)**3/6-F(total,100*D)-F(decay(16*D)[1],4*D)-F(22,35)


def far(a,b,sig):
    # Keep only the pairs {0,p} in each squared modulus.
    L,U=exponentials(a,False),exponentials(b,True)
    weights=[]
    for p in PS:
        if p*p<=M: continue
        if p>7*b: break
        h=lu(D,D-U[p])
        w=S*L[p]*D//((D+h)**2)
        if w: weights.append((p,w))
    assert len(weights)<2000 and all(0<w<=S for p,w in weights)
    H=sum(p*p*w for p,w in weights)
    Z=512
    while 5*H>S*Z*Z: Z*=2
    Z=max(Z,65536)
    E=ceil(5*H,Z*Z)
    idx=np.arange(7*Z//(88*b),Z//2+1,dtype=np.int64)
    count=len(idx)
    arr=np.zeros(count,dtype=np.int64)
    cost=np.maximum(0,B-cosine(Z)[1])
    for r,(p,w) in enumerate(weights):
        arr+=w*cost[(idx*p)&(Z-1)]
        if r%48==47:
            keep=arr<25*S*B
            arr=arr[keep]
            idx=idx[keep]
            if not len(idx): break
    total=sum_exp(-(arr//B)+E)+(count-len(idx))*exp_bound(-25*S+E)
    return ceil(44*sig*total,7*Z),Z

def limits(a,b,odd):
    sig=0
    i=a
    while i<b:
        j=min(b,i*103//100)
        _,_,v,s,t,_=moments(i,j,odd)
        assert t<=22*v*i*i and v>=81*i*i,(i,j,odd,t/(v*i*i),v/i**2)
        sig=max(sig,s)
        i=j
    return sig


EDGES = [310,330,340,380,450,480,530,600,680,780,900,1050,1250,1500,1800,2000,2200]

def certify(a,b,o,spare):
    y=11 if b<=450 else 13 if b<=600 else 17 if b<=900 else 23 if b<=1500 else 31
    X=(a+b)//2
    sig=limits(a,b,o)
    w,Z=far(a,b,sig)
    assert F(w,D)<spare, (a,b,w/D)
    score=moments(X,X,o)[5]
    r,N,k=integral(X,y,o,score)
    cost=ceil(D*sig**2*(X-a)**2,2*a*a*X*X)
    gap=-r-lu(5*sig)-cost
    print(o,a,b,y,sig,'far',w/D,'gap',gap/D,flush=True)
    assert gap>(0 if o else 68*D//10), (a,b,gap)
    return ['S/V' if o else 'V/T',a,b,X,y,sig,Z,w,score,N,k,r,cost,gap]


def run():
    import csv,io,sys
    from pathlib import Path
    if not __debug__: raise RuntimeError('Assertions must be enabled.')
    assert all(x%2==0 for x in EDGES)
    spare=middle()
    assert spare>F(5825,100000) and 802*decay(68*D//10)[1]<D
    out=io.StringIO()
    writer=csv.writer(out,lineterminator='\n')
    writer.writerow('ratio a b center y sigma_max Z far_D logQ_D N refined logIntegral_D tilt_D gap_D'.split())
    for o in [1,0]:
        edges=EDGES if o else [278,286,300]+EDGES
        lo,hi=edges[0],edges[-1]
        start=moments(lo,lo,o)[1]
        end=moments(hi,hi,o)[0]
        print('coverage',o,start,end,flush=True)
        assert start<=14883 and end>=500000
        for a,b in zip(edges,edges[1:]):
            assert a<b and (a+b)%2==0
            writer.writerow(certify(a,b,o,spare))
    path=Path(__file__).with_name('intervals.csv')
    if sys.argv[1:]==['--write']:
        path.write_bytes(out.getvalue().encode('ascii'))
    else:
        assert sys.argv[1:]==[]
        assert path.read_text(encoding='ascii')==out.getvalue()
    print('PASS: 14883 <= n <= 500000')

if __name__=='__main__':
    run()
