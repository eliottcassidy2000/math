#!/usr/bin/env python3
"""The literal 50-vertex host and its relabeling-invariant quotient decoder."""
from itertools import combinations
import json
import random
import sys

PAIRS=list(combinations(range(5),2))
SCORES=(6,5,4,3,6,5,4,5,4,3)


def small_arrow(i,j):
    return (i<j)==bool(set(PAIRS[i])&set(PAIRS[j]))


def host():
    out=[set() for _ in range(50)]
    for i,j in combinations(range(50),2):
        u,v=(i,j) if i//10!=j//10 or small_arrow(i%10,j%10) else (j,i)
        out[u].add(v)
    return out


def decode(out):
    """The quotient in the supplied site labels. Reject other tournaments."""
    n=len(out)
    assert n==50 and all((i in out[j])!=(j in out[i]) for i,j in combinations(range(n),2))
    reach=[]
    for i in range(n):
        S={i}
        while (T:=S|set.union(*(out[u] for u in S)))!=S: S=T
        reach.append(S)
    cells=[]
    todo=set(range(n))
    while todo:
        i=min(todo)
        S={u for u in reach[i] if i in reach[u]}
        cells.append(S)
        todo-=S
    assert len(cells)==5 and all(len(S)==10 for S in cells)
    address={}
    for S in cells:
        deg={u:len(out[u]&S) for u in S}
        bins={d:tuple(u for u in S if deg[u]==d) for d in (3,4,5,6)}
        order=None
        # Only the two size-two blocks warrant a swap guess; directions
        # to these four anchors distinguish the three candidates in each triple.
        for h in (bins[6],bins[6][::-1]):
            for l in (bins[3],bins[3][::-1]):
                anchors=(0,4,3,9)
                candidate=dict(zip(anchors,h+l))
                for i in (1,2,5,6,7,8):
                    picks=[u for u in bins[SCORES[i]] if all(
                        (candidate[k] in out[u])==small_arrow(i,k) for k in anchors)]
                    if len(picks)==1: candidate[i]=picks[0]
                if len(candidate)==10 and len(set(candidate.values()))==10 and all(
                    (candidate[j] in out[candidate[i]])==small_arrow(i,j)
                    for i,j in combinations(range(10),2)):
                    assert order is None
                    order=candidate
        assert order is not None
        for i,u in order.items(): address[u]=(S,i)
    def val(u,v):
        if u==v: return 2
        S,i=address[u]; T,j=address[v]
        if S!=T:return 1
        return 5 if not set(PAIRS[i])&set(PAIRS[j]) else 0
    return [[val(u,v) for v in range(n)] for u in range(n)]


if __name__=='__main__':
    A=host()
    if len(sys.argv)>1 and sys.argv[1]=='--json':
        print(json.dumps(list(map(sorted,A))))
        sys.exit()
    B=decode(A)
    assert all(sum(r)==57 for r in B)
    assert all(sum(B[i][k]*B[k][j] for k in range(50))+B[i][j]==65+56*(i==j)
               for i in range(50) for j in range(50))
    p=list(range(50))
    random.Random(57).shuffle(p)
    C=decode([{v for v in range(50) if p[v] in A[p[u]]} for u in range(50)])
    assert C==[[B[i][j] for j in p] for i in p]
    print('Literal 50-vertex tournament decodes its quotient before and after relabeling.')
