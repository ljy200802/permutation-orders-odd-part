"""Integer bounds for the Fourier circle."""
from math import gcd, prod
from itertools import product
from functools import lru_cache
import numpy as np
from model import D, ceil, decay, lu, ld, exponentials, M, primes

B = 10**7
S = 10**6
C = 2520
DIV = [j for j in range(1,C+1) if C%j==0]
MASKS = [prod(v) for v in product((2,4,8),(1,3,9),(1,5),(1,7))]
PS = list(primes())


@lru_cache(None)
def cosine(n):
    assert n%4==0 and 256<=n<=2**22
    z = np.arange(n//4+1,dtype=np.int64)
    low = z*628318530//n
    hi = (z*628318531+n-1)//n
    A = 10**8
    u,v = 0*z+A,0*z+A
    l,h = u.copy(),v.copy()
    for j in range(2,17,2):
        u = ((u*low//A)*low//A)//(j*(j-1))
        v = -((-((v*hi+A-1)//A)*hi//A)//(j*(j-1)))
        if j%4:
            l,h = l-v,h-u
        else:
            l,h = l+u,h+v
    l,h = (l-1)//10,(h+10)//10
    low = np.concatenate((l[:-1],-h[:0:-1],-h[:-1],l[:0:-1]))
    high = np.concatenate((h[:-1],-l[:0:-1],-l[:-1],h[:0:-1]))
    assert np.all(high-low<=8) and np.all(high>=low)
    return low,high


@lru_cache(None)
def logs():
    k = np.arange(S,7*S,dtype=np.int64)
    return np.r_[np.int64(0),(np.cumsum((S*S+k-1)//k)+S-1)//S]


def logmod(x,y,extra):
    assert max(x.max(),y.max())<6*B
    t = x*x+y*y
    r = np.sqrt(t).astype(np.int64)+1
    assert r.min()>=0 and r.max()<10*B and np.all(r*r>=t)
    return logs()[np.maximum((r+9)//10+extra-S,0)]


def prices(X,y,odd,U,price):
    assert 115<=X<=350 and 7<=y<=31 and 14*X<=M
    top = 14*X
    w = np.array(U[:top+1],dtype=np.int64)
    w[0] = 0
    if not odd:
        w[::2] = 0
    fee = lu(C if odd else 315)
    for q in PS:
        if q>y:
            break
        if q==2 and not odd:
            continue
        k = q
        while k<=top:
            c = q*S if k<=10 else min(q*S,max(S,X*q*S//(4*k*k)))
            if k>10:
                fee+=lu(c,S)
            v = w[k::k]
            v[:] = (v*S+c-1)//c
            k *= q
    w[[j for j in DIV if j<=top]]=0
    info=[]
    for p in PS:
        if p>top: break
        if p<=y: continue
        x=U[p]
        f=max(D,price*(D+lu(D+x,D-x)//2)//100)
        floor = ceil(f*S,D)
        assert floor<=p*S
        v = w[p::p]
        v[:] = (v*S+floor-1)//floor
        for j in DIV:
            if j*p>top: break
            w[j*p] = 0
        info.append((p,floor))
    constants=[]
    for m in (MASKS if odd else [315]):
        t=w.copy()
        val=fee
        if odd:
            for q,k in [(2,8),(3,9),(5,5),(7,7)]:
                h=gcd(k,m)
                if h<k:
                    val+=lu((q-1)*h,k)
                    t[q*h::q*h]=0
        constants.append(val+int(t.sum())+X*U[top])
    return info,constants

def regular(X,info,odd,U,grid):
    # Tabulate by local phase, including a curvature allowance.
    assert len(info)<2000 and U[M]*B<D
    masks=MASKS if odd else [315]
    n=1024*grid
    low,high=cosine(n)
    phase=np.arange(n//2+1,dtype=np.int64)
    all_div=np.array(DIV,dtype=np.int64)
    cos=low[(all_div[:,None]*phase)%n]
    sin=low[(all_div[:,None]*phase-n//4)%n]
    coeff=[]
    for j in DIV:
        v = np.array([ceil(U[p*j]*B,j*D) if p*j<=M else 1 for p,_ in info])
        coeff.append(v if j%2 else -v)
    a=np.array(coeff).T
    assert np.max(np.sum(np.abs(a),axis=1))<5*B
    P=np.array([p for p,_ in info],dtype=np.int64)
    f=np.array([lu(t,S) for p,t in info],dtype=np.int64)
    H2=[]
    for p in P.tolist():
        x=U[p]
        H2.append(ceil(S*(2*x*D+4*x*x),(D-x)**2))
    curv=np.array(H2,dtype=np.int64)
    values=np.empty((len(masks),len(info),len(phase)),dtype=np.int32)
    for i,m in enumerate(masks):
        valid=np.nonzero(m%all_div==0)[0]
        A=a[:,valid]
        re=A@cos[valid]//B
        im=A@sin[valid]//B
        err=200
        L=np.sum(np.abs(A),axis=1)
        assert np.all(5*L<=2*B*P)
        extra=(61*L*L+100*P*(B*B//S)-1)//(100*P*(B*B//S))
        assert np.all(extra<=S//2)
        square=np.minimum(L[:,None]**2,(np.abs(re)+err)**2+(np.abs(im)+err)**2)
        den=100*P[:,None]*(B*B//S)
        extra=(61*square+den-1)//den
        first=logmod(np.abs(B+re)+err,np.abs(im)+err,extra)
        second=(f[:,None]+D//S-1)//(D//S)+(re+err+10*P[:,None]-1)//(10*P[:,None])
        assert first.max()<3*S and second.max()<4*S
        values[i]=np.maximum(first,second)
    return P,curv,values

def exp_bound(t):
    # t scaled by S. Return an upper bound on D*exp(t/S).
    if t<=0:
        return decay(min(32*S,-int(t))*(D//S))[1]
    assert t<20*S
    return ceil(D*D,decay(int(t)*(D//S))[0])


def sum_exp(t):
    # Round up exponents to a grid of step 0.001.
    vals,counts=np.unique(-((-t)//1000),return_counts=True)
    return sum(int(c)*exp_bound(int(v)*1000) for v,c in zip(vals,counts))


def envelope(P,vals,N):
    # Interpolate the max over masks for every coarse angle.
    indices=np.arange(N//2+1,dtype=np.int64)
    total=np.zeros(len(indices),dtype=np.int64)
    w=N//(2*vals.shape[2]-2)
    mx=vals.max(axis=0).astype(np.int64)
    assert 1<=w<=1024 and N%(2*vals.shape[2]-2)==0
    for p,row in zip(P.tolist(),mx):
        i=(indices*p)&(N-1)
        t=np.minimum(i,N-i)
        j=t//w
        u=t%w
        total+=row[j]*(w-u)+row[np.minimum(j+1,vals.shape[2]-1)]*u
    return (total+w-1)//w


def precise(P,vals,N,idx,constants,masks,U,L):
    # All masks at selected angles.
    out=np.zeros((len(masks),len(idx)),dtype=np.int64)
    w=N//(2*vals.shape[2]-2)
    assert 1<=w<=8192 and N%(2*vals.shape[2]-2)==0
    for r in range(0,len(idx),64):
        points=idx[r:r+64]
        i=(P[:,None]*points)&(N-1)
        t=np.minimum(i,N-i)
        j=t//w
        u=t%w
        k=np.arange(len(P))[:,None]
        for z,(m,row) in enumerate(zip(masks,vals)):
            arr=row[k,j].astype(np.int64)*(w-u)+row[k,np.minimum(j+1,vals.shape[2]-1)].astype(np.int64)*u
            out[z,r:r+64]=(arr.sum(axis=0)+w-1)//w
    return out+pure_part(N,idx,constants,masks,U,L)


def pure_part(N,idx,constants,masks,U,L):
    trig=cosine(N)
    out=np.zeros((len(masks),len(idx)),dtype=np.int64)
    for z,m in enumerate(masks):
        out[z]+=constants[z]
        for j in DIV:
            if m%j:continue
            sgn=1 if j%2 else -1
            c=sgn*trig[int(sgn==1)][(idx*j)%N]
            # Use both endpoint enclosures via separately supplied L.
            val=np.where(c>=0,ceil(U[j]*S,D),L[j]*S//D)
            out[z]+=(c*val+j*B-1)//(j*B)
    return out


def integral(X,odd,score,price,grid=1):
    assert grid in (1,2)
    refine=256*grid
    y=7
    U=exponentials(X,True)
    L=exponentials(X,False)
    assert all(0<=u-l<=2 for l,u in zip(L,U))
    info,c=prices(X,y,odd,U,price)
    stop=11*X
    # For p>stop the triangle bound is exp(H(x_p)), including blocked p.
    tail=ceil(X*U[stop]*D,D-U[stop])
    assert all(f==S for p,f in info if p>stop)
    info=[t for t in info if t[0]<=stop]
    P,H,vals=regular(X,info,odd,U,grid)
    masks=MASKS if odd else [315]
    loc=ceil(5*sum(map(int,H)),(2*vals.shape[2]-2)**2)
    constants=[ceil((e-score+tail)*S,D)+loc for e in c]
    assert max(map(abs,constants))<10**10
    curv=sum(int(p)**2*int(h) for p,h in zip(P,H))+S*sum(DIV)
    N=16384*grid
    while 5*curv> S*N*N:
        N*=2
    err=ceil(5*curv,N*N)
    coarse=envelope(P,vals,N)
    cp=pure_part(N,np.arange(N//2+1,dtype=np.int64),constants,masks,U,L)
    pure=max(constants)+ceil(lu(sum(exp_bound(x-max(constants)) for x in constants),D)*S,D)
    coarse+=(cp-np.array(constants)[:,None]).max(axis=0)
    bound=np.maximum(coarse[:-1],coarse[1:])+pure+err
    assert 0<refine<=N//2
    keep=np.argsort(bound,kind='stable')[-refine:]
    R=8*grid
    upper=R*sum_exp(np.delete(bound,keep))
    idx=(keep[:,None]*R+np.arange(R+1)).reshape(-1)
    logv=precise(P,vals,N*R,idx,constants,masks,U,L).reshape(len(c),-1,R+1)
    logv+=ceil(err,R*R)
    upper+=ceil(sum_exp(logv[:,:,:-1])+sum_exp(logv[:,:,1:]),2)
    return score+lu(upper,D*N*R//2),N
