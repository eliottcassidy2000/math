from math import gcd
def row(R,p,q,a,b,m):
    d=7
    out=[0]*m
    for y in range(-R//q-2,R//q+3):
        h=d*R-q*abs(d*y-b)
        if h<0: continue
        L=-((h-p*a)//(d*p))
        U=(h+p*a)//(d*p)
        for x in range(L,min(L+m,U+1)):
            out[(-p*x-q*y)%m]+=(U-x)//m+1
    return out
count=0
for m in (3,5,7,11):
  for p,q in ((1,1),(2,3),(3,5),(1,4),(4,7)):
    if gcd(m,p*q)>1: continue
    P=m*p*q
    for a,b in ((1,2),(2,4),(1,6),(3,5),(2,2),(1,3)):
      lo=(p*a+q*b)//7
      hi=(p*a+q*b+6)//7
      for R in range(15,15+2*m):
        v=row(R+P,p,q,a,b,m); w=row(R,p,q,a,b,m)
        u=[v[i]-w[i] for i in range(m)]
        d=[u[i]-u[(i-1)%m] for i in range(m)]
        e=[0]*m
        e[(-R-lo)%m]+=m
        e[(R+1-hi)%m]-=m
        assert d==e,(m,p,q,a,b,R,d,e)
        count+=1
print(count)
