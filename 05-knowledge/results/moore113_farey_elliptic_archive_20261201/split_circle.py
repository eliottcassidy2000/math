from collections import Counter, deque
from itertools import combinations
p=113
X=[(0,0),(1,1),(2,2),(7,70),(43,92),(91,77),(81,90),(23,72),(18,29),(105,10)]
F=[e for i in range(5) for e in [(i,(i+1)%5),(i,i+5),(i+5,5+(i+2)%5)]]
def edge(u,v):
    return tuple(sorted((u,v)))
def constraint(L,a,b):
    return (L[a][0]-L[b][0])*(L[a][1]-L[b][1])-1
def check(L,q):
    assert len({(u%p,v%p) for u,v in L})==10
    assert {edge(a,b) for a,b in F}=={(a,b) for a,b in combinations(range(10),2)
                                      if constraint(L,a,b)%q==0}
    assert all((constraint(L,a,b)%p)==0 for a,b in F)
def deriv(a,b):
    row=[0]*20
    row[2*a],row[2*a+1]=X[a][1]-X[b][1],X[a][0]-X[b][0]
    row[2*b],row[2*b+1]=-row[2*a],-row[2*a+1]
    return row


def solve(M,rhs):
    A=[[(x%p) for x in row+[r]] for row,r in zip(M,rhs)]
    det=1
    for i in range(len(A)):
        j=next(j for j in range(i,len(A)) if A[j][i]%p)
        A[i],A[j]=A[j],A[i]
        if i!=j:det=-det
        v=A[i][i];det=det*v%p
        A[i]=[x*pow(v,-1,p)%p for x in A[i]]
        for j in range(len(A)):
            if j!=i and A[j][i]:
                t=A[j][i]
                A[j]=[(x-t*y)%p for x,y in zip(A[j],A[i])]
    return det%p,[row[-1] for row in A]


def main():
    check(X,p)
    M=[deriv(a,b)[4:18] for a,b in F[1:]]
    det,h=solve(M,[-constraint(X,a,b)//p for a,b in F[1:]])
    assert det==58
    Y=[(u+p*i,v+p*j) for (u,v),(i,j) in zip(X,[(0,0)]*2+list(zip(h[::2],h[1::2]))+[(0,0)])]
    check(Y,p*p)
    S={(a,pow(a,-1,p)) for a in range(1,p)}
    assert len(S)==112 and not any(((a-1)%p,(b-1)%p) in S for a,b in S)
    Two=Counter(((a+c)%p,(b+d)%p) for a,b in S for c,d in S if (a+c)%p or (b+d)%p)
    assert Counter(Two.values())=={1:112,2:6160}
    assert p*p*6160//4==19664260
    D={(0,0):0};Q=deque(D)
    while Q:
        a,b=Q.popleft()
        for c,d in S:
            v=((a+c)%p,(b+d)%p)
            if v not in D:D[v]=D[(a,b)]+1;Q.append(v)
    assert Counter(D.values())=={0:1,1:112,2:6272,3:6384}
    print('Induced Petersen, anchored determinant 58, first lift, and full split host census verified.')
if __name__=='__main__':main()
