# Exact arithmetic verifier; Python 3, standard library only.
from math import comb
from fractions import Fraction

n,d,m=3250,57,92625
T=comb(n,2)-m
H=1738937382000
L=1892856*n
def scaled_F(V,a,b):
    # b F_V(a/b)
    q=2*a//(V*b)
    return (2*d-1)*a-V*q*(q-1)*b-2*q*(2*a-V*q*b)
def doubled_slack(c):
    A=scaled_F(n-2,2*c,m)
    return A+scaled_F(n-1,A-2*c,T)+2*(L-H)
assert doubled_slack(145319409)==-2094
assert doubled_slack(145319410)==19940
s,E=813,m-2437
D=comb(E,2)-812*(2*comb(56,2)+2*comb(55,2))-2*comb(56,2)
P=812*(56**2+55**2+4*56*55)+56**2
Q=3*E//2
Z=(s//2)*((s-1)//2)*((s-2)//2)*((s-3)//2)//4
upper=Fraction(Z,3*comb(s,4))*(D-P+Q)+Fraction(P,4)
assert upper.numerator//upper.denominator==508394972
