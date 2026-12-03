"""Construct two-sided Boolean families and enumerate Moore paths in specified tournaments."""
from collections import Counter
from itertools import combinations, product
from math import prod

def petersen():
    pairs=list(combinations(range(5),2))
    return [{i for i,y in enumerate(pairs) if set(x).isdisjoint(y)} for x in pairs]

def hoffman_singleton():
    g=[set() for _ in range(50)]
    def connect(u,v):
        g[u].add(v)
        g[v].add(u)
    for i,x in product(range(5),repeat=2):
        connect(5*i+x,5*i+(x+1)%5)
        connect(25+5*i+x,25+5*i+(x+2)%5)
        for j in range(5):
            connect(5*i+x,25+5*j+(x+i*j)%5)
    return g

def edge_grid(g, s, t):
    rows=sorted(g[s]-{t})
    cols=sorted(g[t]-{s})
    grid=[[next(iter(g[a]&g[b])) for b in cols] for a in rows]
    return rows,cols,grid

def pack(g,s,t,parts):
    rows, cols, grid = edge_grid(g,s,t)
    q = len(rows)
    assert sum(parts)==q and min(parts)>=2 and len(parts)>=2
    left=[]
    picked=set()
    for i,b in enumerate(parts):
        candidates=[x for x in grid[i] if not(g[x]&picked)]
        if i==0:
            x=grid[i][0]
            other=[y for y in candidates if y!=x and grid[1][0] not in g[y]]
            leaves=[x]+other[:b-1]
        elif i==1:
            x=grid[i][0]
            assert x in candidates
            leaves=[x]+[y for y in candidates if y!=x][:b-1]
        else:
            leaves=candidates[:b]
        assert len(leaves)==b
        left.append([rows[len(parts)+i],rows[i],*leaves])
        picked.update(leaves)
    load=[sum(row[j] in picked for row in grid) for j in range(q)]
    cols_used=sorted(range(q),key=lambda j:load[j])[:len(parts)][::-1]
    assert load[cols_used[-1]]==0 and max(load[j] for j in cols_used)<=1
    spacers=sorted(set(range(q))-set(cols_used))
    right=[]
    picked_right=set()
    for j,k,b in zip(cols_used,spacers,parts):
        leaves=[row[j] for row in grid if row[j] not in picked and not (g[row[j]]&picked_right)][:b]
        assert len(leaves)==b
        picked_right.update(leaves)
        right.append([cols[k],cols[j],*leaves])
    a=sum(left,[]); b=sum(right,[])[::-1]
    middle=sorted(set(range(len(g)))-set(a+b))
    return a+middle+b
def lift(g,order):
    n=len(order)
    out=[sum(1<<j for j in range(i+1,n+1)) for i in range(n+1)]
    for i,j in combinations(range(n),2):
        if order[j] in g[order[i]]:
            out[i]^=1<<(j+1)
            out[j+1]^=1<<i
    return out

def compatible_paths(out,d):
    """Enumerate without any bound on work, dynamically constructing decoded columns."""
    n=len(out)-1
    full=(1<<(n+1))-1
    scores=[row.bit_count() for row in out]
    by_score={v:sum(1<<i for i,score in enumerate(scores) if score==v) for v in set(scores)}
    path=[]
    adj=[0]*n
    deg=[0]*n
    steps=0
    sols=[]
    def visit(rem,previous_left):
        nonlocal steps
        steps+=1
        k=len(path)
        if not rem:
            if all(t==d for t in deg): sols.append(tuple(path))
            return
        choices=rem & (out[path[-1]] if k else full)
        if k==0: choices &= by_score.get(n-d,0)
        if k==n: choices &= by_score.get(d,0)
        while choices:
            bit=choices & -choices
            choices^=bit
            v=bit.bit_length()-1
            back=out[v] & ~rem
            if k and back.bit_count()!=previous_left: continue
            nxt=scores[v]-n+k+d-previous_left
            if k<n and not max(0,d-n+1+k)<=nxt<=min(k,d): continue
            new=[]
            zone=0
            ok=True
            if k:
                for i,x in enumerate(path[:-1]):
                    if back & (1<<x):
                        if deg[i]>=d or zone & ((1<<i)|adj[i]):
                            ok=False
                            break
                        new.append(i)
                        zone |= (1<<i)|adj[i]
            if not ok: continue
            if k:
                for i in new:
                    adj[i]|=1<<(k-1)
                    deg[i]+=1
                adj[k-1]=sum(1<<i for i in new)
                deg[k-1]=len(new)
            path.append(v)
            visit(rem^bit,nxt)
            path.pop()
            if k:
                for i in new:
                    adj[i]^=1<<(k-1)
                    deg[i]-=1
                adj[k-1]=deg[k-1]=0
    visit(full,0)
    return sols,steps

def phases(n, placements):
    """Placements specify side, distance from that end, and number of star leaves."""
    for moves in product(*(range(width) for _,_,width in placements)):
        graph, tour = list(range(n)), list(range(n+1))
        for (reverse,offset,width),step in zip(placements,moves):
            for sequence in (graph,tour):
                if reverse:
                    sequence.reverse()
                chunk=sequence[offset:offset+width+1]
                sequence[offset:offset+width+1]=chunk[2:2+step]+chunk[:2]+chunk[2+step:]
                if reverse:
                    sequence.reverse()
        yield graph, tuple(tour)

def verify_box(g,order,placements):
    n=len(order)
    out=lift(g,order)
    seen=set()
    paths=set()
    for graph,tour in phases(n,placements):
        board=tuple(lift(g,[order[i] for i in graph]))
        assert board not in seen
        seen.add(board)
        for i,j in combinations(range(n+1),2):
            assert bool(board[i] & (1<<j)) == bool(out[tour[i]] & (1<<tour[j]))
        paths.add(tour)
    return paths

def hamilton(out):
    n=len(out)
    dp=[[0]*n for _ in range(1<<n)]
    for v in range(n):
        dp[1<<v][v]=1
    for mask,row in enumerate(dp):
        for u,count in enumerate(row):
            if not count:
                continue
            avail=out[u] & ~mask
            while avail:
                bit=avail & -avail
                avail^=bit
                dp[mask|bit][bit.bit_length()-1]+=count
    return sum(dp[-1])

def rotation_components(paths):
    full=set(paths)
    pool=set(paths)
    sizes=[]
    while pool:
        queue=[pool.pop()]
        count=0
        incidences=0
        while queue:
            p=queue.pop()
            count+=1
            for i in range(len(p)-2):
                a,b,c=p[i:i+3]
                for triple in [(b,c,a),(c,a,b)]:
                    q=p[:i]+triple+p[i+3:]
                    incidences+=q in full
                    if q in pool:
                        pool.remove(q)
                        queue.append(q)
        sizes.append((count,incidences//2))
    return sorted(sizes)

def run():
    g=petersen()
    order=[0,9,8,5,1,2,6,7,4,3]
    out=lift(g,order)
    paths,steps=compatible_paths(out,3)
    assert len(paths)==7 and hamilton(out)==43283
    assert rotation_components(paths)==[(1,0),(2,1),(4,4)]
    assert len({tuple(bool(out[path[j+1]] & (1<<path[i])) for i,j in combinations(range(10),2))
                for path in paths})==7
    print('Petersen: 7 marked paths, 43,283 ordinary paths; rotation components 1,2,4.')
    g=hoffman_singleton()
    # Explicit witnesses make the results independent of a random shuffler.
    orders=[
        [0,1,4,25,30,35,40,45,13,28,34,47,10,42,20,43,24,26,29,9,16,49,12,7,11,
         18,6,39,37,14,22,19,8,48,2,15,33,31,41,32,21,36,23,38,17,3,46,44,27,5],
        [0,1,4,25,30,35,40,45,8,16,7,13,11,31,43,12,33,9,20,47,48,28,10,26,37,
         14,41,23,22,49,29,42,21,19,15,24,6,17,44,46,39,5,38,36,18,34,32,27,3,2]]
    for i,order in enumerate(orders):
        placements=[(False,0,7)]+([(True,0,3)] if i==1 else [])
        box=verify_box(g,order,placements)
        paths,steps=compatible_paths(lift(g,order),7)
        assert set(paths)==box and len(box)==7*(3 if i else 1)
        print('Hoffman–Singleton: exact filtered count',len(paths),'search states',steps)
    for parts in [(3,3),(2,2,2)]:
        placements=[]
        offset=1
        for width in parts:
            placements.extend([(False,offset,width),(True,offset,width)])
            offset+=width+2
        histogram=Counter()
        for s in range(len(g)):
            for t in sorted(g[s]):
                order=pack(g,s,t,parts)
                paths,_=compatible_paths(lift(g,order),7)
                histogram[len(paths)]+=1
                if s==0 and t==1:
                    assert set(paths)==verify_box(g,order,placements)
        expected={81:350} if parts==(3,3) else {64:344,96:6}
        assert histogram==expected
        print('350 edge choices; leaf partition',parts,'full path counts',sorted(histogram.items()))
    assert prod([3]*18+[2])**2 == 4*3**36
    print('Degree 57 conditional board lower bound:',4*3**36)

if __name__=='__main__':
    run()
