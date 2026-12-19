"""Direct check using full cycle lengths, with distinguished-letter recursion."""
import csv
from fractions import Fraction
from math import lcm, factorial
from pathlib import Path

def run():
    if not __debug__:raise RuntimeError('Enable assertions')
    with Path(__file__).with_name('lower.csv').open(encoding='ascii') as f:
        rows=list(csv.DictReader(f))
    states=[{(1,1):1}]
    for n in range(61):
        if n:
            layer={}
            ways=1
            for j in range(1,n+1):
                for (order,sign),count in states[n-j].items():
                    key=lcm(order,j),sign*(-1)**(j-1)
                    layer[key]=layer.get(key,0)+ways*count
                ways*=n-j
            states.append(layer)
        assert sum(states[n].values())==factorial(n)
        E,O=[sum(k*m for (k,s),m in states[n].items() if s==parity) for parity in [1,-1]]
        V=sum(k*m for (k,s),m in states[n].items() if k%2)
        if n==13:
            assert E==46287964867 and E+O==118551513523
            assert 100*O>101*E
            print(n,E,O,E+O)
        for key,total in [('V',V),('T',E+O)]:
            value=int(rows[n][key+'_mantissa'])*Fraction(2)**int(rows[n][key+'_exponent'])
            assert 0<value*factorial(n)<=total
    print('PASS independent exact check through n=60')

if __name__=='__main__':
    run()
