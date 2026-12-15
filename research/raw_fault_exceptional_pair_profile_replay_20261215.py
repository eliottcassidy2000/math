"""Check the incidence arithmetic after the Reed–Muller weight bound."""
from itertools import product
allow=[]
for n0,n1,n2,n3 in product(range(33),repeat=4):
    n4=32-n0-n1-n2-n3
    if n4<0 or n1+2*n2+3*n3+4*n4!=96:
        continue
    p=n2+3*n3+6*n4
    w=n0+n2+n4
    if p<=103 and (w==0 or w>=16) or p<=110 and n4>=14:
        allow.append((n0,n1,n2,n3,n4,p,w))
assert allow==[(0,0,0,32,0,96,0),(0,0,14,4,14,110,28)]
print(allow)
