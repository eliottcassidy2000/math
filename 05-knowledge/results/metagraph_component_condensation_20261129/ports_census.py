from collections import Counter, defaultdict
from scc_replay import cuts, unpack
from itertools import combinations
def census(n):
    free = [(u,v) for u,v in combinations(range(n),2) if v-u>1]
    idx = dict(zip(free,range(len(free))))
    size=1<<len(free); ones=size-1
    rev = [idx[n-1-v,n-1-u] for u,v in free]
    tau=[0]*size
    for i in range(1,size):
        l=i&-i
        tau[i]=tau[i^l] | 1<<rev[l.bit_length()-1]
    cls=[-1]*size; counts={}; hf={}
    def children(x):
        rows=[0]*n
        for u,v in combinations(range(n),2):
            if v-u>1 and x>>idx[u,v]&1: u,v=v,u
            rows[u]|=1<<v
        def visit(word, rem):
            if not rem:
                yield sum((1^(rows[word[i]]>>word[j]&1))<<e for e,(i,j) in enumerate(free))
                return
            rr=rem if not word else rem&rows[word[-1]]
            while rr:
                l=rr&-rr;rr^=l
                yield from visit(word+[l.bit_length()-1],rem^l)
        yield from visit([], (1<<n)-1)
    for x in range(size):
        if cls[x]>=0: continue
        t=Counter(children(x))
        assert len(set(t.values()))==1
        for y in t: cls[y]=x
        counts[x]=len(t)
        hf[x]=sum(t.values())
    merged=lambda x:min(cls[x],cls[tau[x]])
    f=Counter(cls[x] for x in range(size) if tau[x]==x)
    reducible={x for x in counts if cuts(n,x)}
    boundary=Counter()
    rows=defaultdict(Counter)
    for x in range(size):
        if cls[x] not in reducible:continue
        c=cls[x]
        other=cls[x^ones]
        assert other not in reducible
        blue=tau[x]==x
        rows[c][(int(blue),other)]+=1
        if x<=tau[x]:
            paired=(not f[c]) + (not f[other])
            boundary[(blue,paired)]+=1
    boundary_targets={j for row in rows.values() for _,j in row}
    def weak(x):
        a=unpack(n,x)
        whole=(1<<n)-1
        for m in range(1,whole):
            other=whole^m
            if sum((a[i]&other).bit_count() for i in range(n) if m>>i&1)==1:
                return True
        return False
    assert boundary_targets == {x for x in counts if x not in reducible and weak(x)}
    print(n,'strong classes',len(counts)-len(reducible),'with boundary ports',len(boundary_targets))
    twins=defaultdict(list)
    for c,row in rows.items():
        twins[(hf[c],f[c]>0,tuple(sorted(row.items())))].append(c)
    groups=[r for r in twins.values() if len(r)>1]
    print(n,'reducible classes',len(rows),'boundary by (blue,paired ends)',sorted(boundary.items()),
          'twin groups',len(groups),'twinned classes',sum(map(len,groups)), 'sample',groups[:5])
    assert (n,len(rows),len(groups)) in {(5,6,2),(6,21,0),(7,103,0),(8,872,0)}
    if n<=6:
        print('verified exact row equality among reducible classes; samples')
        for g in groups[:5]:print(g, hf[g[0]], rows[g[0]])
    if n==5:
        assert boundary == {(True,0):2,(False,1):6}
        assert {c:cuts(n,c) for c in (0,1,2,8)} == {0:(1,2,3,4),1:(3,4),2:(4,),8:(1,4)}
    return groups


if __name__=='__main__':
    from sys import argv
    for n in range(5,1+(int(argv[1]) if len(argv)>1 else 7)): census(n)
