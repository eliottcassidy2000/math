from collections import Counter
from itertools import combinations

def compatible(n,code):
    rev=[i^1 for i in range(n)]
    if n%2:rev[-1]=n-1
    index={};orient={}
    for i,j in combinations(range(n),2):
        if (i,j) in index:continue
        k=len(orient)
        v,w=rev[j],rev[i]
        index[i,j]=(k,0)
        index[min(v,w),max(v,w)]=(k,int(v>w))
        orient[k]=True
    rows=[0]*n
    for (i,j),(k,e) in index.items():
        if ((code>>k)&1)^e:rows[i]|=1<<j
        else:rows[j]|=1<<i
    return rows

def extend(n,reps):
    es=tuple((i,j) for i,j in combinations(range(n),2) if j-i>1)
    allmask=(1<<len(es))-1
    index={e:i for i,e in enumerate(es)}
    rev=[index[n-1-j,n-1-i] for i,j in es]
    def refl(x):
        return sum(1<<i for j,i in enumerate(rev) if x>>j&1)
    def till(rows):
        def walk(p,rem,avail):
            if not rem:
                yield sum(1<<b for b,(i,j) in enumerate(es) if not rows[p[i]]>>p[j]&1)
                return
            while avail:
                v=avail&-avail;avail^=v;i=v.bit_length()-1
                yield from walk(p+[i],rem^v,rows[i]&rem)
        yield from walk([], (1<<n)-1, (1<<n)-1)
    classes=[Counter(till(compatible(n,x))) for x in reps]
    ids={t:i for i,T in enumerate(classes) for t in T}
    longest=1<<index[0,n-1]
    edges=Counter()
    for i,T in enumerate(classes):
        for t in T:
            if t&longest:continue
            other=t^allmask
            if other not in ids:continue
            r=refl(t)
            assert ids[r]==i
            if r<t:continue
            edges[('blue' if r==t else 'black',i,ids[other])]+=1
    print('n',n,'classes as (mass,height,minmask)',[(len(T),sum(T.values()),min(T)) for T in classes])
    print(edges)
    return edges
if __name__=='__main__':
 for n,reps in [(8,(1,39,450)),(10,(1,7816,4898))]:
    E=extend(n,reps)
    assert E==Counter({('blue',i,(i+1)%3):1 for i in range(3)})
