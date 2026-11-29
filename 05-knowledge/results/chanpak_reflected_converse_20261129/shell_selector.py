"""The four integer coefficients selecting a word around an arbitrary exterior."""
from itertools import combinations, permutations, product

CASES = [(3,(30,52,56,50,32,1),(1,5)),(5,(160,145,67,7,13,30,59,124),(0,2)),
         (7,(988,433,74,34,236,645,938,780,60,286),(8,9))]


def shell_data(rows, first, second):
    # Order the ports so the initial directed arc goes from first to second.
    if not rows[first] >> second & 1:
        first,second=second,first
    w=[v for v in range(len(rows)) if v not in (first,second)]
    n=len(w)
    full=(1<<n)-1
    edges = [sum((rows[v]>>u&1)<<j for j,u in enumerate(w)) for v in w]
    c = [(rows[first]>>v&1)-(rows[second]>>v&1) for v in w]
    def end_table(out):
        table=[[0]*n for s in range(full+1)]
        for i in range(n):
            table[1<<i][i]=1
        for s in range(1,full+1):
            for i,h in enumerate(table[s]):
                if h:
                    m=out[i]&~s
                    while m:
                        bit=m&-m
                        table[s|bit][bit.bit_length()-1]+=h
                        m-=bit
        return table
    ends=end_table(edges)
    starts=end_table([full ^ a ^ (1<<i) for i,a in enumerate(edges)])
    h=[sum(v) for v in ends]
    h[0]=1
    ev=[0,0]
    tot=[0,0]
    for s in range(1,full+1):
        for j, tbl in enumerate((ends,starts)):
            ways=sum(x*y for x,y in zip(c,tbl[s])) * h[full^s]
            tot[j]+=ways
            if s.bit_count()%2==0:
                ev[j]+=ways
    return tot,ev


def coefficient_gain(rows,i,j,l,r):
    tot,ev=shell_data(rows,i,j)
    return (l//2)*tot[0]+(l%2)*ev[0]+(r//2)*tot[1]+(r%2)*ev[1]


def count_paths(rows):
    n=len(rows)
    dp=[[0]*n for _ in range(1<<n)]
    for v in range(n):
        dp[1<<v][v]=1
    for s,row in enumerate(dp):
        for v,count in enumerate(row):
            if count:
                avail=rows[v]&~s
                while avail:
                    bit=avail&-avail
                    dp[s|bit][bit.bit_length()-1]+=count
                    avail-=bit
    return sum(dp[-1])


def add_words(rows,a,b,left,right):
    out=list(rows)
    for place,word in [('left',reversed(left)),('right',right)]:
        for bit in word:
            v=len(out)
            new=0
            for u in range(v):
                beats_new=bit if u in (a,b) else place=='right'
                if beats_new:
                    out[u]|=1<<v
                else:
                    new|=1<<u
            out.append(new)
    return out


def paired_heights(rows,a,b):
    other=list(rows)
    other[a] ^= 1<<b
    other[b] ^= 1<<a
    return count_paths(rows),count_paths(other)


def check():
    for p,rows,(a,b) in CASES:
        print('Inherited perfect seed:',p,shell_data(rows,a,b))
        for left,right in [((1,),()),((),(0,)),((1,0),(1,0))]:
            l=int('0'+''.join(map(str,left)),2)
            r=int('0'+''.join(str(1-x) for x in right[::-1]),2)
            lo,hi=paired_heights(add_words(rows,a,b,left,right),a,b)
            assert (hi-lo)//2==1+coefficient_gain(rows,a,b,l,r)
    rows=(3070,4092,4088,1520,2016,2496,1408,1280,1536,232,2593,984)
    assert paired_heights(rows,10,11)==(8127,8129)
    triangles={t for t in combinations(range(10),3)
               if all(sum(rows[u]>>v&1 for v in t)==1 for u in t)}
    assert triangles=={(3,4,9),(3,8,9),(5,8,9),(6,8,9),(7,8,9)}
    assert shell_data(rows,10,11)==([-2901,1920],[-1464,970])
    partial=list(rows)
    partial[10] ^= 1<<11
    assert count_paths(partial)==7738
    other=list(partial)
    other[11] ^= 1<<10
    for g in (rows,other):
        degrees=[r.bit_count() for r in g]
        assert sorted(degrees)!=sorted(11-d for d in degrees)
        groups=[[v for v,d in enumerate(degrees) if d==a] for a in sorted(set(degrees))]
        aut=0
        for parts in product(*(permutations(group) for group in groups)):
            f=dict(zip(sum(groups,[]),[v for block in parts for v in block]))
            aut+=all((g[u]>>v&1)==(g[f[u]]>>f[v]&1) for u in f for v in f)
        assert aut==1
    print('One-feedback witness:',paired_heights(rows,10,11),sorted(triangles))


if __name__=='__main__':
    check()
