from itertools import combinations, product

def truth(x):
    if not x: raise AssertionError('certificate mismatch')

def make(edges,n):
    A=[set() for _ in range(n)]
    for i,j in edges:A[i].add(j);A[j].add(i)
    return A

def test_moore(A,d):
    truth(len(A)==d*d+1)
    for i,E in enumerate(A):
        truth(len(E)==d and i not in E)
        for j in range(i):
            truth(len(E&A[j])+int(j in E)==1)

def panels(h):
    # Each fibre is a pentagon in its own coordinates; the cross slope is 3.
    e={(5*i+x,5*i+(x+1)%5) for i in range(2*h) for x in range(5)}
    glue={}
    for i,j in product(range(h),repeat=2):
        (a,b)=(3,(3*i*j)%5); p=i; q=h+j
        glue[p,q]=a,b;glue[q,p]=pow(a,-1,5),(-b*pow(a,-1,5))%5
        for x in range(5):e.add((5*p+x,5*q+(a*x+b)%5))
    return make(e,10*h),glue

def affine_check(G,M):
    h=len(G)//5
    for i,j in combinations(range(h),2):
        K=[k for k in range(h) if (i,k) in M and (k,j) in M]
        if (i,j) in M:
            truth(not K)
        else:
            rows=[((M[k,j][0]*M[i,k][0])%5,
                   (M[k,j][0]*M[i,k][1]+M[k,j][1])%5) for k in K]
            truth(len(rows)==5 and len(set(rows))==5 and len({a for a,b in rows})==1)

def count_cols(A,groups):
    mp={x:i for i,g in enumerate(groups) for x in g}
    Q=[]
    for g in groups:
        V=set()
        for x in g:
            r=[0]*len(groups)
            for y in A[x]:r[mp[y]]+=1
            V.add(tuple(r))
        truth(len(V)==1)
        Q.append(next(iter(V)))
    return Q

def signed_owner(A):
    n=len(A);T=[set() for _ in range(2*n)]
    def arc(a,b):T[a].add(b)
    for i in range(n):
        arc(2*i,2*i+1)
        for j in range(i+1,n):
            a=2*i+int(j in A[i])
            for b in (2*j,2*j+1):
                arc(a,b);arc(b,a^1)
    order=[2*i+int(i+1 in A[i]) for i in range(n-1)]+[2*n-2]
    order+= [x^1 for x in reversed(order)]
    truth(all(b in T[a] for a,b in zip(order,order[1:])))
    return T

def decode(T):
    n=len(T)//2
    q=[(i,j) for i,j in combinations(range(n),2) if all(x in T[2*i+1] for x in (2*j,2*j+1))]
    truth(all((j in T[i])==(i^1 in T[j^1]) and ((j in T[i])!=(i in T[j])) for i,j in combinations(range(2*n),2)))
    return make(q,n)

def Q_check(A,d,a,b,c):
    n=len(A);s=(d*d+1)//n
    q=[[a if i==j else b if j in A[i] else c for j in range(n)] for i in range(n)]
    return all(sum(r)==d for r in q) and all(sum(q[i][k]*q[k][j] for k in range(n))+q[i][j]-(d-1)*(i==j)==s for i in range(n) for j in range(n))

def main():
    C=make([(i,(i+1)%5) for i in range(5)],5)
    P,g=panels(1); H,f=panels(5)
    for A,d in ((C,2),(P,3),(H,7)):
        test_moore(A,d)
        truth(decode(signed_owner(A))==A)
        print('degree',d,'vertices',len(A),'involutory folded tournament',2*len(A))
    affine_check(P,g);affine_check(H,f)
    Q=count_cols(H,[(list(range(5*i,5*i+5))+list(range(25+5*i,30+5*i))) for i in range(5)])
    truth(Q==[tuple(3 if j==i else 1 for j in range(5)) for i in range(5)])
    print('HS nested Petersen quotient diagonal 3 off-diagonal 1')
    for G in (C,P,H):
        d=len(G[0]);n=len(G);answers=[]
        for a in range(58):
            for b in range(58):
                r=57-a-b*d
                if r<0 or r%(n-1-d):continue
                c=r//(n-1-d)
                if Q_check(G,57,a,b,c):answers.append((a,b,c))
        print('degree 57 coarse carrier order',n,'(internal, adjacent, nonadjacent):',answers)
        truth(answers=={5:[(5,13,13),(17,10,10)],10:[(6,9,4),(12,5,5)],50:[(8,1,1)]}[n])
if __name__=='__main__':main()
