from itertools import combinations, product

def classical(A):
    n=len(A)
    d=[{} for _ in range(1<<n)]
    for i in range(n):d[1<<i][i]=1
    for S in range(1,1<<n):
        for u,c in d[S].items():
            for v in range(n):
                if A[u][v] and not(S>>v&1):
                    d[S|1<<v][v]=d[S|1<<v].get(v,0)+c
    return sum(d[-1].values())

def mm(A,B):
    Bt=list(zip(*B))
    return [[sum(x*y for x,y in zip(row,col)) for col in Bt] for row in A]

def table(A,mult=mm):
    n=len(A);m=1<<n
    F=[[0]*n for _ in range(m)]
    layers=[[] for _ in range(n+1)]
    for S in range(1,m):layers[S.bit_count()].append(S)
    for u in range(n):F[1<<u][u]=1
    for k in range(1,n):
        S=layers[k]
        B=mult([F[s] for s in S],A)
        for s,row in zip(S,B):
            for v in range(n):
                if not (s>>v&1):F[s|1<<v][v]=row[v]
    return F

def neighborhood(A,mult=mm):
    F=table(A,mult)
    G=table(list(zip(*A)),mult)
    C=mult(list(zip(*F)), G[::-1])
    n=len(A);H=sum(F[-1])
    delta={(u,v):C[v][u]-C[u][v] for u in range(n) for v in range(n) if A[u][v]}
    for u in range(n):
        assert sum(A[u][v]*C[u][v] for v in range(n))==H-F[-1][u]
        assert sum(A[v][u]*C[v][u] for v in range(n))==H-G[-1][u]
    return H,delta

def board(n,bits):
    A=[[0]*n for _ in range(n)]
    for (u,v),b in zip(combinations(range(n),2),bits):
        A[u][v]=b;A[v][u]=1-b
    return A

def main():
    n=5;tot=0;plus=0
    for bits in product((0,1),repeat=10):
        A=board(n,bits)
        H,delta=neighborhood(A)
        assert H==classical(A)
        for (u,v),x in delta.items():
            A[u][v],A[v][u]=0,1
            assert classical(A)-H==x
            A[u][v],A[v][u]=1,0
            tot+=1;plus+=x==2
    print('Exact independent order-five reversal checks:',tot)
    print('Of those labeled reversals, +2 responses:',plus)
    print('Every weighted row and column check passed.')

if __name__=='__main__':main()
