from collections import Counter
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
    graph=[Counter() for _ in range(3)]; inc=Counter()
    for x in range(size):
        y=x^ones
        if x>y or (x,y)>tuple(sorted((tau[x],tau[y]))):continue
        assert (tau[x]==x)==(tau[y]==y)
        # A non-blue twin is always different: the fixed tile (0,n-1) is not complemented by tau.
        assert tau[x]!=y
        m1,m2=merged(x),merged(y)
        i,j=sorted((m1,m2))
        k=(0 if tau[x]==x else 1)
        graph[k][i,j]+=1
        if k:
            inc[i]+=1;inc[j]+=1
            if not f[i] and not f[j]:
                graph[2][i,j,(cls[x]!=m1)^(cls[y]!=m2)]+=1
    for x in counts:
        if merged(x)!=x:continue
        if f[x]: assert inc[x]==(counts[x]-f[x])//2
        else: assert inc[x]==counts[x]
    print(n,len(counts),len(f),[sum(g.values()) for g in graph], "black types",Counter((bool(f[i])+bool(f[j])) for (i,j),v in graph[1].items() for _ in range(v)))
    pure_negative = {(i,j):v for (i,j,s),v in graph[2].items() if i==j and s}
    odd_self = sum(inc[x]%2 for x in f)
    print("Blue loops, sheet-exchanging black loops (edges, nodes), odd black-degree SC:",
          sum(v for (i,j),v in graph[0].items() if i==j),
          sum(pure_negative.values()), len(pure_negative), odd_self)
    if n in (5,6,7,8):
        assert (len(counts),len(f),sum(graph[0].values()),sum(graph[1].values()),
                sum(graph[2].values()),sum(pure_negative.values()),len(pure_negative),odd_self)=={
            5:(12,8,8,12,0,0,0,2),6:(56,12,32,240,157,9,7,6),
            7:(456,88,256,8064,5104,35,27,40),8:(6880,176,2048,523264,496342,208,164,84)}[n]
    assert all(hf[x]%4==1 for x in f) if n%2==0 else True
    if n==5:
        print('nodes:',[(x,counts[x],hf[x],f[x]) for x in counts if merged(x)==x])
        print(graph[:2])
        assert set(graph[1]) == {(1,4),(2,13),(2,5),(4,5),(6,6),(2,4),
                                 (2,6),(2,12),(6,13),(13,13),(5,12),(4,13)}
        witness = next(x for x in counts if len({(t>>idx[1,3])&1 for t in children(x)})==2)
        print("Class with both two-endpoint deletion parents at n=5:", witness)
    return graph, counts, f
if __name__=='__main__':
    from sys import argv
    for n in range(3,1+(int(argv[1]) if len(argv)>1 else 7)): census(n)
