"""Physical B6 on two-flank boards. Arguments: cut, coefficient rows, ID/graph6 stream.
Print retained ID/graph6 pairs to stdout. NumPy is required.
"""
import sys
from collections import defaultdict
from itertools import combinations, permutations
from math import gcd
from functools import reduce

import numpy as np


def read_graph(word, n):
    small, wide = n, 12-n
    matrix = [[0]*small for _ in range(wide)]
    bit = 0
    assert len(word) == 12 and ord(word[0]) == 75
    for j in range(1,12):
        for i in range(j):
            if ((ord(word[1+bit//6])-63) >> (5-bit%6)) & 1:
                assert i < small <= j
                matrix[j-small][i] = 1
            bit += 1
    return matrix


def permanent(matrix):
    if not matrix:
        return 1
    n = len(matrix)
    rows = [sum(x<<j for j,x in enumerate(row)) for row in matrix]
    dp = [0]*(1<<n)
    dp[0] = 1
    for used in range((1<<n)-1):
        possible = rows[used.bit_count()] & ~used
        while possible:
            bit = possible & -possible
            possible -= bit
            dp[used|bit] += dp[used]
    return dp[-1]


def cofactors5(matrix):
    return [permanent([row for k,row in enumerate(matrix) if k not in (i,j)])
            for i,j in combinations(range(7),2)]


def balanced(matrix, ids, coeff):
    n = 6
    co = np.array([[permanent([[x for k,x in enumerate(row) if k!=j]
                               for t,row in enumerate(matrix) if t!=i])
                    for j in range(n)] for i in range(n)], dtype=np.int32)
    perm = permanent(matrix)
    offset = perm*(48-sum(map(sum,matrix)))
    # Each row of weights holds all six row contributions for one upper order.
    weighted = np.sort(orders @ co.T, axis=1)
    low = offset + np.min(weighted @ weights[::-1])
    high = offset + np.max(weighted @ weights)
    retained=[i for i in ids if perm==coeff[i][7] and low<=coeff[i][6]<=high]
    if not attained or not retained:
        return retained
    target={coeff[i][6]-offset for i in retained}
    found=set()
    # Attainable lower scores are independent of attainable upper scores.
    # At fixed upper scores, each lower-side arc contributes one of two
    # integer weights. All 15 choices are independent, hence a subset sum.
    for row in score_vectors @ co.T:
        q=sorted(map(int,row))
        base=sum(q)+sum(q[i] for i,j in combinations(range(6),2))
        span=sum(q[j]-q[i] for i,j in combinations(range(6),2))
        pending=[t for t in target if base<=t<=base+span]
        if not pending:
            continue
        bits=1
        for i,j in combinations(range(6),2):
            bits |= bits << (q[j]-q[i])
        for t in pending:
            if (bits>>(t-base))&1:
                found.add(t)
                target.remove(t)
        if not target:
            break
    return [i for i in retained if coeff[i][6]-offset in found]


def wide_vectors(start, stop):
    masks=np.arange(start,stop,dtype=np.uint32)
    rows=np.zeros((7,len(masks)),dtype=np.uint8)
    edges=list(combinations(range(7),2))
    for bit,(i,j) in enumerate(edges):
        forward=((masks>>bit)&1).astype(np.uint8)
        rows[i] |= forward<<j
        rows[j] |= (1-forward)<<i
    degrees=pop[rows]
    return np.stack([degrees[i]+degrees[j]+degrees[i]*degrees[j]-pop[rows[i]&rows[j]]
                     for i,j in edges],axis=1).astype(np.float32)


def wide(graphs, coeff):
    todo=[]
    for word,ids in graphs.items():
        co=cofactors5(read_graph(word,5))
        ordered=sorted(co)
        div=reduce(gcd,co)
        if div==0:
            continue
        # 1 <= W <= 36; 266 <= sum W <= 294.
        low=sum(co)+35*sum(ordered[:7])
        high=sum(co)+35*sum(ordered[-7:])+28*ordered[-8]
        target={coeff[i][6] for i in ids if low<=coeff[i][6]<=high and coeff[i][6]%div==0}
        if target:
            todo.append((word,ids,target,co))
    print("5x7 after rearrangement and gcd:",len(todo),"graphs",file=sys.stderr)
    found=defaultdict(set)
    for start in range(0,1<<21,8192):
        if not todo:
            break
        profiles=wide_vectors(start,start+8192)
        next_round=[]
        for at in range(0,len(todo),128):
            part=todo[at:at+128]
            # All terms are nonnegative integers and each exact dot product is
            # below 21*36*120 < 2**24, so binary32 BLAS evaluates them exactly.
            values=profiles @ np.asarray([r[3] for r in part],dtype=np.float32).T
            for j,(word,ids,target,co) in enumerate(part):
                col=values[:,j]
                for b in tuple(target):
                    if np.any(col==b):
                        target.remove(b)
                        found[word].add(b)
                if target:
                    next_round.append((word,ids,target,co))
        todo=next_round
    return ((i,word) for word,ids in graphs.items() for i in ids if coeff[i][6] in found[word])


if __name__=='__main__':
    n=int(sys.argv[1])
    coeff=[list(map(int,line.split())) for line in open(sys.argv[2])]
    graphs=defaultdict(list)
    for line in open(sys.argv[3]):
        i,word,*_=line.split()
        graphs[word].append(int(i))
    if n==6:
        attained = len(sys.argv)>4 and sys.argv[4]=='attained'
        if attained:
            possible={(0,0,0,0,0,0)}
            for x,y in combinations(range(6),2):
                updated=set()
                for profile in possible:
                    for i in (x,y):
                        v=list(profile)
                        v[i]+=1
                        updated.add(tuple(v))
                possible=updated
            score_vectors=np.asarray(sorted(possible),dtype=np.int32)+1
        weights=np.arange(1,7,dtype=np.int32)
        orders=np.asarray(list(permutations(weights)),dtype=np.int32)
        result=((i,word) for word,ids in graphs.items()
                for i in balanced(read_graph(word,n),ids,coeff))
    else:
        assert n==5
        pop=np.asarray([i.bit_count() for i in range(128)],dtype=np.uint8)
        result=wide(graphs,coeff)
    for i,word in result:
        print(i,word)
