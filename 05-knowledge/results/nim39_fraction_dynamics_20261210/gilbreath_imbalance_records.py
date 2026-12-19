"""No-split intervals and adjacent rivals in integer difference triangles."""
from itertools import product

def deadlines(w, letter):
    """Return disjoint deadlines imposed by the neighbor on letter's far side."""
    u = len(w)
    while u:
        n = w[-u:].count(letter)
        if not n:
            break
        u = n - 1
        yield len(w)-u

def test(M,n):
    count=0
    repeated=0
    latest=(0,(),'',None)
    for a in product(range(M+1), repeat=n):
        if max(a)!=M or 1 not in a:
            continue
        t=[a]
        while len(t[-1])>1:
            z=t[-1]
            t.append(tuple(abs(x-y) for x,y in zip(z,z[1:])))
        for x, s in enumerate(a):
            if s!=1:
                continue
            w=''
            for j,r in enumerate(t):
                if x==0 or x==len(r)-1:
                    break
                u,v=r[x-1],r[x+1]
                if bool(u)==bool(v):
                    break
                w+='L' if not u else 'R'
                x-=int(not u)
                count+=1
                assert t[j+1][x]==1
                if w.endswith(('LL','RR')):
                    repeated+=1
                    z=x+3 if w[-1]=='L' else x-1
                    assert t[j-1][z]>=2
                    q=list(deadlines(w[:-2],w[-1]))
                    assert len(q)<=M-2
                    payments=[]
                    for i in range(j-1,0,-1):
                        b,c=t[i-1][z:z+2]
                        if min(b,c):
                            payments.append(i)
                        z+=int(c>b)
                    assert all(any(i<p<=j for p in payments)
                               for i,j in zip([0]+q,q))
                    if len(w)>latest[0]:
                        latest=(len(w),a,w,q)
    print(M,n,count,repeated,latest)

if __name__=='__main__':
    for M,n in ((2,12),(3,10),(4,9)):
        test(M,n)
