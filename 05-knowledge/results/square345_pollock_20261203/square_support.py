"""Check the square contacts, marked birth, and ordinary tournaments in one labeling."""
from itertools import combinations
from math import comb, isqrt
from pathlib import Path
import sys

prior = Path(__file__).resolve().parent.parent / 'paley21_quintic_ports_20261203'
sys.path.insert(0, str(prior))
from ports_check import (MARKS, dual, flip, indices, join, ranked_suffix, require,
                         right, spine, spine_profile, rooted_profile)


def square_pair(i, j):
    return i != j and isqrt(i+j)**2 == i+j


def square_graph(sites):
    return {i: {j for j in sites if square_pair(i,j)} for i in sites}


def rooted_pentagons(adj, w, undirected=False):
    cycles = set()
    for b in adj[w]:
        for c in adj[b]-{w,b}:
            for d in adj[c]-{w,b,c}:
                for e in adj[d]-{w,b,c,d}:
                    if w in adj[e]:
                        tail = (b,c,d,e)
                        cycles.add(min(tail,tail[::-1]) if undirected else tail)
    return cycles


def components(adj):
    unseen = set(adj)
    parts = []
    while unseen:
        todo = [unseen.pop()]
        part = set(todo)
        while todo:
            more = adj[todo.pop()] & unseen
            unseen -= more
            part |= more
            todo.extend(more)
        parts.append((len(part),sum(len(adj[v]) for v in part)//2))
    return sorted(parts)


def row(j):
    return comb(j+1,3)


def check_prefix():
    seed = set(range(1,13))
    births = {v: sorted(u for u in range(1,v) if square_pair(u,v)) for v in range(13,20)}
    require(births == {13:[3,12],14:[2,11],15:[1,10],16:[9],17:[8],
                       18:[7],19:[6,17]}, 'full-prefix birth sets')
    leaves = {v for v,nbr in births.items() if len(nbr)==1}
    initial = square_graph(seed)
    final = square_graph(seed|leaves)
    require(components(initial)==[(3,2),(4,3),(5,4)], 'seed paths')
    require(components(final)==[(4,3),(5,4),(6,5)], 'filtered forest')
    require(components(square_graph(seed|{17,18,19}))==[(4,3),(4,3),(7,7)], 'literal variant')
    require(components(square_graph(range(1,20)))==[(19,20)], 'full graph')
    gains = {u: row(1+len(final[u]))-row(1+len(initial[u])) for u in seed}
    require({u:d for u,d in gains.items() if d}=={9:3,8:3,7:6}, 'old-vertex gains')
    base = seed|{16,17,20}
    g0,g1 = square_graph(base),square_graph(base|{29})
    require(g1[29]=={7,20} and len(g0[7])==len(g0[20])==2, 'two initial ranks')
    require(not rooted_pentagons(g0,7,True) and
            rooted_pentagons(g1,7,True)=={(9,16,20,29)}, 'induced marked birth')
    require(not rooted_pentagons(square_graph(range(1,29)),7,True) and
            rooted_pentagons(square_graph(range(1,30)),7,True)=={(9,16,20,29)},
            'first marked pentagon in the full prefix')
    g45 = square_graph(range(1,46))
    closing = {tail for tail in rooted_pentagons(g45,17) if tail[-1]==19}
    require(closing=={(32,4,45,19)}, 'first pentagon containing 17-19')
    print('Filtered birth gains 3, 3, 6. First pentagon at 7: n=29; on 17-19: n=45.')


def check_board(k, rows):
    n = 10+k
    w = n-1-(k+2)
    left = spine(470<<k,n)
    off = len(left)
    b = off+7
    stage = []
    for i in (3,4):
        core = flip(join(left,dual(right(i))),n,b)
        rank_vector = rows[i]
        cap = rank_vector[-1]-(k+12)
        board = ranked_suffix(core,cap,rank_vector[:-1])
        require(indices(board, tuple(range(len(core),len(core)+4))+(w,))==rank_vector,
                'all five fixed marks')
        stage.append(board)
    before,after = stage
    core_size = off+9
    size = len(before)
    by_rank = {1+before[v].bit_count():v for v in range(core_size,size)}
    labels = {off+6:8, b:17, off+1:19, off+4:9, off+3:16, by_rank[3]:7,
              by_rank[4]:18, n:32, w:4, off+2:45}
    protected = {label for v,label in labels.items() if v<core_size}
    candidates = iter(j for j in range(46,size+1)
                      if all(not square_pair(j,x) for x in protected))
    for v in range(core_size):
        if v not in labels:
            labels[v] = next(candidates)
    remainder = iter(sorted(set(range(1,size+1))-set(labels.values())))
    for v in range(core_size,size):
        if v not in labels:
            labels[v] = next(remainder)
    require(set(labels.values())==set(range(1,size+1)), 'one bijection, same at both ends')
    edits = set()
    for i,j in combinations(range(size),2):
        if (before[i]^after[i])>>j & 1:
            edits.add((labels[i],labels[j]) if before[i]>>j & 1 else (labels[j],labels[i]))
    require(edits=={(9,16),(8,17),(17,19),(18,7)},'four physical orientations')
    require(all(square_pair(i,j) for i,j in edits),'all flips supported')
    require((1+before[by_rank[3]].bit_count(),1+after[by_rank[3]].bit_count())==(3,4),
            'old square vertex 7 is the physical rank-raising mark')
    for board,wanted in ((before,set()),(after,{(45,19,17,32)})):
        # The common downstream suffix admits no return to the core.
        adj = {labels[i]: {labels[j] for j in range(core_size)
                           if board[i]>>j & 1 and square_pair(labels[i],labels[j])}
               for i in range(core_size)}
        require(rooted_pentagons(adj,4)==wanted,'all square-supported marked pentagons')
    h,r,e = spine_profile(470<<k)
    heights = []
    for i in (3,4):
        hb,rb,eb = rooted_profile(right(i),7)
        heights.append(h*hb+r*rb-e*eb)
    require(heights==[2*sum(map(row,rows[i]))+1 for i in (3,4)],'ordinary heights')
    print('Host, ordinary heights, square-supported directed pentagons at mark 4:',
          size,heights,'0 -> 1 via (4,45,19,17,32)')


if __name__=='__main__':
    check_prefix()
    for k,rows in MARKS.items():
        check_board(k,rows)
