def U(l):
    a,b=2,488
    for j in range(1,l):
        a,b=b,488*b-a
    return b-2*(-1)**l

def v(n,p):
    a=0
    while n%p==0:
        n//=p
        a+=1
    return a

for l in range(1,57):
    assert v(U(l),3)==(0 if l%2 else 5+2*v(l,3))
    assert v(U(l),5)==1+2*v(l,5)
