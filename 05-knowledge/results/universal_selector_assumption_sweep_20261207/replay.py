from itertools import permutations, product
import json
import sys
from functools import lru_cache

def require(ok, detail=None):
    if not ok: raise RuntimeError(detail or "verification failed")

@lru_cache(None)
def base(rows):
    n=len(rows)
    H=0
    ev=[0]*n
    od=[0]*n
    W=[[0]*n for _ in range(n)]
    require(all(rows[i]>>i&1==0 and all(((rows[i]>>j&1)+(rows[j]>>i&1))==1 for j in range(i)) for i in range(n)))
    for p in permutations(range(n)):
        bad=[i for i in range(1,n) if not rows[p[i-1]]>>p[i]&1]
        if not bad:
            H+=1
            cuts=range(n)
        elif len(bad)==1:
            cuts=bad
        else:
            continue
        for k in cuts:
            a,b=p[k],p[-1]
            if (n-k)%2:
                od[a]+=1
            else:
                ev[a]+=1
                W[a][b]+=1
    return H,ev,od,W

def profile(rows,m):
    H,ev,od,W=base(tuple(rows))
    S=[i for i in range(len(rows)) if m>>i&1]
    R_e=sum(ev[i] for i in S)
    R_o=sum(od[i] for i in S)
    E=sum(W[i][j] for i in S for j in S)
    return H,R_e,R_o,E

def expand(rows,m,word):
    n=len(rows)
    q=list(rows)+[0]*(len(word)+1)
    z=len(q)-1
    for i in range(n):
        for j in range(n,z):
            q[i]|=1<<j
        if m>>i&1:
            q[z]|=1<<i
        else:
            q[i]|=1<<z
    for j,b in enumerate(word,n):
        q[j]|=((1<<z)-1)^((1<<(j+1))-1)
        if b: q[z]|=1<<j
        else: q[j]|=1<<z
    return q

def hcount(rows):
    n=len(rows)
    d=[[0]*n for _ in range(1<<n)]
    for i in range(n): d[1<<i][i]=1
    for s in range(1,1<<n):
        for i,val in enumerate(d[s]):
            if not val: continue
            k=rows[i]&~s
            while k:
                b=k&-k
                d[s|b][b.bit_length()-1]+=val
                k^=b
    return sum(d[-1])

def predicted(profile_data,word):
    h,e,o,W=profile_data
    h0=h+2*(e-W)
    U=0
    for n,b in enumerate(word):
        if not b:
            h0+= (2*o if n==0 else (e+o)*2**n+h*(U+(U&1)))
        U=2*U+b
    return h0

if __name__=="__main__":
    data=json.load(open(sys.argv[1]))
    for row in data["witnesses"]:
        b,A,rows,m=row["b"],row["a"],row["r"],row["x"]
        P=profile(rows,m)
        h,e,o,W=P
        require((h-2*W,e+o)==(b,A),(row,P))
        for k in (1,2,3):
            require(hcount(expand(rows,m,[0]*k))==b+A*2**k,(row,k))
    P=profile([2,44,9,17,39,77,31],9)
    print("B37 witness H, R_even, R_odd, E:",P)
    controls=[([2,44,9,17,39,77,31],9),([4,1,2],3),([6,4,0],5),([0],1)]
    checks=0
    for rows,m in controls:
        for n in range(6):
            for word in product((0,1),repeat=n):
                require(hcount(expand(rows,m,word))==predicted(profile(rows,m),word),(rows,m,word))
                checks+=1
    print(len(data["witnesses"]),"exact profiles checked; mixed-word checks:",checks)
