from itertools import combinations, permutations
from collections import Counter

def data(n):
    pairs=list(combinations(range(n),2))
    chords=[(i,j) for i,j in pairs if j-i>1]
    idx={e:k for k,e in enumerate(chords)}
    rej=[idx[n-1-j,n-1-i] for i,j in chords]
    m=len(chords)
    U=(1<<m)-1
    def tau(x):
        return sum(((x>>i)&1)<<k for i,k in enumerate(rej))
    codes={}
    for t in range(U+1):
        def arc(u,v):
            if u>v:return 1-arc(v,u)
            return 1-((t>>idx[u,v])&1) if v-u>1 else 1
        def code(p):
            return sum(arc(p[i],p[j])<<k for k,(i,j) in enumerate(pairs))
        codes[t]=min(map(code,permutations(range(n))))
    M={t:min(codes[t],codes[tau(t)]) for t in codes}
    return m,U,tau,codes,M

def switch():
    m,U,tau,C,M=data(5)
    masses=Counter(M.values())
    B={tuple(sorted((a,a^U))) for a in M if tau(a)!=a}
    original={tuple(sorted((a,a^U))) for a in M}
    def tag(a,b):
        return tuple(sorted(((masses[M[a]],M[a]),(masses[M[b]],M[b]))))
    Q=Counter(tag(*f) for f in B)
    want=[]
    for a,b in sorted(B):
        for c,d in sorted(B):
            if len({a,b,c,d,tau(a),tau(b),tau(c),tau(d)})!=8:continue
            if (a^c).bit_count()%2:continue
            old={tuple(sorted(e)) for e in [(a,b),(c,d),(tau(a),tau(b)),(tau(c),tau(d))]}
            new={tuple(sorted(e)) for e in [(a,d),(c,b),(tau(a),tau(d)),(tau(c),tau(b))]}
            diff=Counter(tag(*f) for f in new);diff.subtract(Counter(tag(*f) for f in old))
            if any(i==j and v!=0 and sum(u==i[0] for u in masses.values())==1 for (i,j),v in diff.items()):
                want.append((old,new,{k:v for k,v in diff.items() if v}))
    o,w,z=want[0]
    A=(original-o)|w
    assert Counter(x for e in A for x in e)==Counter(x for e in original for x in e)
    assert A=={tuple(sorted((tau(a),tau(b)))) for a,b in A}
    assert {e for e in A if all(tau(x)==x for x in e)}==original-B
    assert all((x^y).bit_count()%2==0 for x,y in w)
    print('old/new',sorted(o),sorted(w),'merged changes',z)
    print('masses',sorted(masses.values()),'blue,black',len(original-B),len(B))
    print('ordinary switch vertex slots',[(a,C[a],M[a],masses[M[a]]) for a in sorted({x for e in w for x in e})])


def coords(m):
    return [(a,b) for a in range(1,m+1) for b in range(a,m+1)]
def sym(m):
    W=coords(m); O={}
    for a,b in W:O[a,b]=min((a,b),(m+1-b,m+1-a))
    keys=sorted(set(O.values()))
    for vals in __import__('itertools').product((0,1),repeat=len(keys)):
        c=dict(zip(keys,vals))
        yield {k:c[O[k]] for k in W}
def main():
    switch()
    test=0
    for m in range(1,5):
        for h in (1,2):
            D=Counter()
            W=coords(m)
            for f in sym(m+h):D[tuple(f[e] for e in W)]+=1
            for g in sym(m):
                good=all(g[a,b]==g[a+h,b+h] for a,b in W if b+h<=m)
                c=sum((max(h-l,0)+1)//2 for l in range(1,m+1))+sum((l+1)//2 for l in range(1,h+1))
                assert D[tuple(g[e] for e in W)]==(1<<c if good else 0)
                test+=1
    for m in range(1,41):
        q=2*m+1;Q=q+2
        for a,b in coords(m):
            r=a*b%q;l=a*b%Q;h=(a+1)*(b+1)%Q
            P=r+q*((l-r)*pow(q,-1,Q)%Q)
            S=(h-l-1)%Q
            D=__import__('math').isqrt(S*S-4*P)
            assert (P,S,D)==(a*b,a+b,b-a)
    assert 1+11==6+6 and (1*11-6*6)%25==0
    print('Exact extension comparisons:',test,'; CRT tile round trips through m=40.')
if __name__=='__main__':main()
