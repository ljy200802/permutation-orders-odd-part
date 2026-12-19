"""Check all numerical bounds and compare or regenerate the report."""
import argparse
import csv
from fractions import Fraction as F
from pathlib import Path
from bounds import (START, SECOND, STOP, TARGET, OLD, D, M, primes,
                    factor_data, lower, exponentials, blocks, row, decay)
import check_arc
import check_gap


def constants():
    assert M==360000 and START==1800 and SECOND==2040 and STOP==20000
    assert TARGET==500000 and OLD==30000000
    exp_u = lambda k: F(decay(k)[1],D)
    exp_l = lambda k: F(decay(k)[0],D)
    assert exp_l(34*D//10)>F(33,1000) and exp_u(16*D//10)<F(202,1000)
    assert exp_u(10*D)+F(1,800)<exp_l(66*D//10)
    assert exp_l(17*D//100)>F(84,100)
    assert max(h for _,h in check_gap.TABLE)<=1700
    assert exp_l(D//7+1)*116>100
    assert exp_l(D//20)>F(95,100)
    for i in range(33,202):
        x = F(i+1,1000)
        pen = sum(k*x**(k-1) for k in (2,4,6,8,10))
        pen += sum(F((k-j)**2,j*k)*x**(k+j-1)
                   for k in range(2,11) for j in range(1,k) if (k-j)%2)
        assert F(i,1000)*(1-x)**2*(1-pen)>F(1,40)
    assert F(1,2)-F(28,24*25)>=F(45,100)
    assert F(1,2)-F(28,24*4)>=F(1,5)
    r,t = F(7,5),F(18,5)
    base = r-r**3/6
    t1 = exp_u(882*D//1000)/(F(9,10)*r)
    t2 = exp_u(2592*D//1000)/(F(2,5)*t)
    t3 = 1600000*(exp_u(12*D)/3000+F(22,7)*exp_u(23*D))
    assert (base-t1-t2-t3)*7>F(22,6)
    assert 4*exp_u(10*D)<exp_l(8*D)


def main(write_report):
    constants()
    check_gap.main()
    check_arc.main()
    P = primes()
    data = factor_data(P)
    for X,odd in [(START,0),(SECOND,1),(STOP,0),(STOP,1)]:
        lo,hi,*_ = lower(P,data,X,X,36,odd,exponentials(X,False),exponentials(X,True))
        print("Endpoint mean",X,"TV"[odd],lo,hi,flush=True)
        assert lo>=OLD if X==STOP else hi<=TARGET
    rows = []
    prev = START
    for a,b,y in blocks():
        assert prev==a<b<=STOP and 5*b<=6*a and 10<y<600
        header,models = row(P,data,a,b,y)
        _,_,_,count,cost,res,rep,arc = header
        assert arc>=12*D and (a<SECOND or count>=400)
        assert len(models)==1+int(a>=SECOND)
        for odd,(lo,hi,v,sig,f,bonus,h,margin) in enumerate(models):
            assert v>=(18*a)**2 and sig<=1600000
            assert f<=28*v*a*a
            assert margin>(D//2 if odd else 10*D), (a,b,odd,margin)
            rows.append([a,b,y,"TV"[odd],count,arc,lo,hi,v,sig,f,bonus,h,cost,res,rep,margin])
        prev = b
    assert prev==STOP and any(r[0]==SECOND for r in rows)
    for mode in "TV":
        seq = [r for r in rows if r[3]==mode]
        print("Model",mode,"rows",len(seq),"minimum margin x 1000 rounded down",
              min(r[-1] for r in seq)*1000//D)
    labels = ['a','b','y','lower_model','prime_count','middle_arc','mean_lower','mean_upper',
              'variance_lower','sd_upper','fourth_sum_upper','bonus','gap','price','residual',
              'repeat','margin']
    def fmt(j,v):
        if j==5 or j>=11:
            return f'{v//D}.{v%D:012d}'
        return str(v)
    report = [labels]+[[fmt(i,x) for i,x in enumerate(r)] for r in rows]
    path = Path(__file__).with_name('intervals.csv')
    if write_report:
        with path.open('w',encoding='ascii',newline='') as handle:
            csv.writer(handle,lineterminator='\n').writerows(report)
    with path.open(encoding='ascii',newline='') as handle:
        assert list(csv.reader(handle))==report
    print("PASS",len(rows),"model intervals")


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    parser = argparse.ArgumentParser()
    parser.add_argument('--write-report',action='store_true')
    main(parser.parse_args().write_report)
