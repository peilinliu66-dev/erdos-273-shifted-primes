# Rational roots for the DFT. Entries rounded down in units of 10^-18.
# 65 terms for sin,cos at arguments in [0,2*pi].
from math import factorial
from fractions import Fraction
from pathlib import Path
def atan(n):
    return sum(Fraction((-1)**i,(2*i+1)*n**(2*i+1)) for i in range(50))
pi=16*atan(5)-4*atan(239)
D=10**40
P=pi.numerator*D//pi.denominator
assert 7**130*D<factorial(130)
with Path('near_roots.dat').open('w',encoding='ascii') as f:
    for n in range(1,256):
        for i in range(n):
            x=2*i*P//n
            a=D;b=x
            c=a;s=b
            for j in range(1,65):
                a=-(a*x*x)//(D*D*(2*j-1)*(2*j))
                b=-(b*x*x)//(D*D*(2*j)*(2*j+1))
                c+=a;s+=b
            print(c//10**22,s//10**22,file=f)
