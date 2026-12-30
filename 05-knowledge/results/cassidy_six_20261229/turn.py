"""Rational margins and a finite probe of the mirror-run accounting."""
from fractions import Fraction as F
from itertools import product

def A(k,l):
    return k/(2*k+2), F(1,2)+l/(2*k+2)
def Bstep(k,l):
    return l-F(1,2),k+F(1,2)
k,l=F(0),F(1)
for op in (Bstep,A,A,Bstep,A):
    k,l=op(k,l)
assert (k,l)==(F(1,9),F(13,18))
B,S=F('3.48'),F('1.075')
a0=F('1.73')
assert a0/28+S*F(57,140)<F(1,2)
assert 2*a0+2*S-B>2
rows=[('.998','1.054','.055'),('1.054','1.0697','.0699'),
      ('1.0697','1.0739','.074'),('1.0739','1.075','.0751')]
for row in rows:
    lo,hi,u=map(F,row)
    kernel=(1-hi+u)/2
    derivative=min((1-l+2*k)*lo-k*B,lo/4,B-F(9,4)-S)-2*u
    mass=B/2-S-2*u-F(1,2)
    print(row,'kernel',kernel,'derivative',derivative,'mass',mass)
    assert min(kernel,derivative,mass)>0 and 6*u<F(1,2)
p=2+4*S
assert p==F(63,10)
print("site exponent",p,"band error",(160-p)/80)
assert F(1,56)/F(57,140)==F(5,114)
assert 2+(2+F(1,28))/F(57,140)==7
assert F(5,114)/(7-p)==F(25,399)

# E = empty, L = lower heavy, U = upper heavy. Account in units of alpha.
tested=0
for length in range(1,13):
    for word in product("ELU",repeat=length):
        if 'LU' in ''.join(word):
            continue
        tested+=1
        e=word.count('E')
        runs=sum(x!='E' and (i==0 or word[i-1]!=x) for i,x in enumerate(word))
        cost=runs+(word[0]!='U')+{'E':2,'U':1,'L':0}[word[-1]]
        assert cost<=2*e+2
print("side patterns through 12 pairs",tested)
