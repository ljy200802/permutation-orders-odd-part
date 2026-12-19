from pathlib import Path
import csv,io,sys
from model import D,ld,ceil,decay
from phase import integral

ROOT=Path(__file__).resolve().parent
START,END=4097,14882

def read_lower(path):
    v,t=[],[]
    with path.open(encoding="ascii",newline="") as f:
        rows=csv.reader(f)
        assert next(rows)==['n','V_mantissa','V_exponent','T_mantissa','T_exponent']
        for row in rows:
            n,a,b,c,d=map(int,row)
            assert n==len(v) and 0<=n<=END
            for arr,m,e in [(v,a,b),(t,c,d)]:
                assert 2**30<=m<2**31 and -100<=e<=250
                arr.append(ld(m<<max(0,e),1<<max(0,-e)))
    assert len(v)==END+1
    return v,t

def run():
    if not __debug__: raise RuntimeError('Enable assertions')
    fine=sys.argv[1:]==['--fine']
    v,t=read_lower(ROOT/'lower.csv')
    assert 402*decay(6*D)[1]<D
    out=io.StringIO()
    w=csv.writer(out,lineterminator='\n')
    w.writerow(['ratio','X','price','shift','N','log_bound_D','first','last','min_gap_D'])
    for o,den,centers in [(1,v,[(180,65,40),(215,65,46),(260,69,53)]),
                          (0,t,[(150,80,44),(185,80,52),(230,80,60),(270,80,68)])]:
        label='S/V' if o else 'V/T'
        best=[-1000*D]*(END+1)
        for x,price,shift in centers:
            upper,N=integral(x,o,shift*D,price)
            if fine:
                finer,_=integral(x,o,shift*D,price,grid=2)
                print('fine / D',finer,'decrease / D',upper-finer,flush=True)
                assert finer<=upper
            good=[]
            for n in range(START,END+1):
                gap=den[n]-upper-ceil(n*D,x)
                if gap>(0 if o else 6*D):
                    good.append(n)
                best[n]=max(best[n],gap)
            assert good and len(good)==good[-1]-good[0]+1
            row=[label,x,price,shift,N,upper,good[0],good[-1],min(den[n]-upper-ceil(n*D,x) for n in good)]
            print(*row,flush=True)
            w.writerow(row)
        margin,n=min((best[n],n) for n in range(START,END+1))
        print(label,'minimum margin / D',margin,'at',n)
        assert margin>(0 if o else 6*D)
    target=ROOT/'centers.csv'
    if sys.argv[1:]==['--write']:
        target.write_bytes(out.getvalue().encode('ascii'))
    else:
        assert fine or sys.argv[1:]==[]
        assert target.read_text(encoding='ascii')==out.getvalue()
    print('PASS',END-START+1,'degrees from',START,'to',END)

if __name__=='__main__':
    run()
