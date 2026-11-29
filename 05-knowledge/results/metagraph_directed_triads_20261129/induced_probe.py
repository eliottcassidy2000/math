from all_even import data
from collections import Counter
from itertools import combinations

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
    classes=[Counter(till(x)) for x in reps]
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
    from sys import argv
    for n in range(8,1+(int(argv[1]) if len(argv)>1 else 16),2):
        E=extend(n,data(n)[0])
        assert E==Counter({('blue',i,(i+1)%3):1 for i in range(3)})
