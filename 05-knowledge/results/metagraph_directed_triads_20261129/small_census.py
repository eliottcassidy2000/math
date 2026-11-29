"""Colored, directed merged-metagraph triads, with literal edge multiplicities."""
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
    inc=Counter()
    arrows=[Counter(),Counter()]; witnesses={}
    longest=1<<idx[0,n-1]
    start_bits=sum(1<<k for k,(i,j) in enumerate(free) if i==0)
    end_bits=sum(1<<k for k,(i,j) in enumerate(free) if j==n-1)
    c3={}
    for u in counts:
        d=list(range(n-1,-1,-1))
        for k,(i,j) in enumerate(free):
            if u>>k&1:d[i]-=1;d[j]+=1
        c3[u]=n*(n-1)*(n-2)//6-sum(k*(k-1)//2 for k in d)
    for x in range(size):
        y=x^ones
        if x>y or (x,y)>tuple(sorted((tau[x],tau[y]))):continue
        assert (tau[x]==x)==(tau[y]==y)
        # A non-blue twin is always different: the fixed tile (0,n-1) is not complemented by tau.
        assert tau[x]!=y
        m1,m2=merged(x),merged(y)
        i,j=sorted((m1,m2))
        k=(0 if tau[x]==x else 1)
        tail,head=(m2,m1) if x&longest else (m1,m2)
        arrows[k][tail,head]+=1
        u=y if x&longest else x
        a=n-1-(u&start_bits).bit_count();b=(u&end_bits).bit_count()
        assert c3[head]-c3[tail]==a-b-1
        if k==0:
            assert a+b==n-1
        if tail!=head and 5<=n<=8 and (0<f[tail]<counts[tail]) and (0<f[head]<counts[head]):
            open_mask=y if x&longest else x
            witnesses.setdefault((k,tail,head),open_mask)
        if k:
            inc[i]+=1;inc[j]+=1
    for x in counts:
        if merged(x)!=x:continue
        if f[x]: assert inc[x]==(counts[x]-f[x])//2
        else: assert inc[x]==counts[x]
    nodes={x:(counts[x]*(1 if f[x] else 2),hf[x],f[x]) for x in counts if merged(x)==x}
    return nodes,arrows,witnesses

def summarize(n):
    N,A,W=census(n)
    M={x for x,(s,_,f) in N.items() if 0<f<s}
    # This loop also counts loops/parallel links as impurities in a literal C3.
    totals=[]
    for layers in [(0,1),(0,),(1,)]:
        arc=sum((A[k] for k in layers),Counter())
        adj={x:set() for x in M}
        for a,b in arc:
            if a!=b and a in M and b in M:
                adj[a].add(b);adj[b].add(a)
        t=c=0
        clean=Counter()
        for a in sorted(M):
            for b in adj[a]:
                if b<=a:continue
                for z in adj[a]&adj[b]:
                    if z<=b:continue
                    t+=1
                    for order in ((a,b,z),(a,z,b)):
                        sides=tuple(zip(order,order[1:]+order[:1]))
                        if not all(arc[e] for e in sides):continue
                        if order==(a,b,z) or not all(arc[e[::-1]] for e in sides):c+=1
                        if (all(arc[e]==1 and arc[e[::-1]]==0 for e in sides)
                            and all(not arc[v,v] for v in order)):
                            colors=tuple(sorted(next(k for k in layers if A[k][e]) for e in sides))
                            clean[colors]+=1
        totals.append((t,c,clean[(0,0,0)],clean[(1,1,1)]))
    print(n,'mixed classes',len(M),'combined, blue, black:',totals)
    expected={
        4:[(0,0,0,0),(0,0,0,0),(0,0,0,0)],
        5:[(4,1,0,0),(0,0,0,0),(0,0,0,0)],
        6:[(20,6,1,0),(18,3,2,0),(0,0,0,0)],
        7:[(870,318,0,7),(0,0,0,0),(472,164,0,8)],
        8:[(3910,797,191,1),(2707,427,231,0),(103,41,0,6)],
    }
    # For the individual black layer, print but do not equate with clean in the combined graph.
    assert totals[0]==expected[n][0] and totals[1]==expected[n][1]
    assert totals[2]==expected[n][2]
    if n==4:
        assert A[0]=={(0,2):1,(2,2):1} and A[1]=={(1,2):1}
    if n==5:
        validate={(4,5):1,(5,6):0,(6,4):0,(4,13):1,(5,13):0,(6,13):1}
        for e,k in validate.items():
            assert A[k][e]==1 and not any(A[j][e[::-1]] for j in (0,1))
        assert A[1][6,6]==A[1][13,13]==1
    C={6:(8,90,45),7:(310,698,656),8:(13616,25880,44848)}.get(n)
    if C:
        k=int(n!=6)
        assert all(C[v] in M for v in range(3))
        sides=tuple(zip(C,C[1:]+C[:1]))
        assert all(A[k][e]==1 and A[1-k][e]==0 and not any(A[j][e[::-1]] for j in (0,1)) for e in sides)
        assert not any(A[j][v,v] for v in C for j in (0,1))
        print('literal C3 masks:',C,'(mass,height,blue):',[N[i] for i in C],
              'open flags:',[W[k,u,v] for u,v in sides])
    if n==6:
        print('exterior (blue-out,blue-in,black-out,black-in):',[
            tuple(sum(m for (a,b),m in g.items() if ((b==u and a not in C) if flip
                                   else (a==u and b not in C)))
                  for g in A for flip in (False,True)) for u in C])

if __name__=='__main__':
    from sys import argv
    for n in range(4,1+(int(argv[1]) if len(argv)>1 else 8)):
        summarize(n)
