from itertools import combinations, product
def fourth(A):
    return sum((A[i][j]*A[k][l]-A[i][k]*A[j][l]+A[i][l]*A[j][k])**2
               for i,j,k,l in combinations(range(len(A)),4))
def extend(A,b,c,s):
    n=len(A)
    return [A[i]+[b[i],c[i]] for i in range(n)]+[[-x for x in b]+[0,s],[-x for x in c]+[-s,0]]
tests=0
for n in range(2,5):
    pairs=list(combinations(range(n),2))
    for bits in product((-1,1),repeat=len(pairs)):
        A=[[0]*n for _ in range(n)]
        for (i,j),s in zip(pairs,bits): A[i][j]=s; A[j][i]=-s
        for b in product((-1,1),repeat=n):
            for c in product((-1,1),repeat=n):
                v=sum(b[i]*A[i][j]*c[j] for i in range(n) for j in range(n))
                assert fourth(extend(A,b,c,1))-fourth(extend(A,b,c,-1))==-4*v
                tests+=1
print('two-port fourth coefficient exact checks:',tests)
B=2000; bank=[[] for _ in range(B+1)]
for u in range(1,B+1):
    x=u;h=q=0;seen=set()
    while x not in seen:
        seen.add(x)
        if u<x<=B and x>2: bank[x].append((q,h,u))
        q+=x%2; h+=1; x=(3*x+1)//2 if x%2 else x//2
    assert x in (1,2)
P=[(q,h,u,r,7*q-4*h) for r in range(3,B+1) for q,h,u in bank[r] if 3**q>2**h]
T=[((r-u-1)//(2**h-3**q),r,q,h,u) for r in range(3,B+1) for q,h,u in bank[r] if 2**h>3**q]
print('terminal words, growing, empty targets:',len(P)+len(T),len(P),sum(not bank[r] for r in range(3,B+1)))
print('max q',max(P),'max debt',max(P,key=lambda x:x[4]),'max contracting lift',max(T))
