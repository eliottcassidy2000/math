"""Exact rooted ports, marked endpoint counts and six-flip septuple repairs."""
from itertools import combinations, permutations
from math import comb, isqrt
from pathlib import Path
import sys

R = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(R / 'five_site_fermat_lifts_20261203'))
from lift_check import dual, flip, hamilton_count, join, rooted_profile

# Each right port is in the dual orientation. For this family its root is 0.
LOW0 = (56,109,121,32,10,80,25)
LOW1 = (112,109,105,97,14,80,16)
UP0 = (38,68,176,151,227,202,13,67)
UP1 = (112,197,177,151,226,202,12,65)
UP2 = (112,5,225,23,230,202,10,75)
PORTS = (LOW0,LOW1,UP0,UP1,UP2)
PROFILES = ((55,105,9),(51,109,7),(455,665,63),(481,639,61),(465,655,49))
REPAIR_ARCS = ((6,1),(7,1),(4,2),(2,6),(7,3))

# Lower external ranks at the two endpoints; upper ranks comprise four external
# ranks and left vertex 0 at the common final rank in each vector.
MARKS = {
    4: (((5,6,9,13,17),(2,4,10,13,17)),
        ((3,5,13,20,36),(3,9,14,19,36),(4,9,14,19,36))),
    10: (((2,3,19,22,78),(2,7,15,24,78)),
         ((5,7,17,64,147),(3,10,49,53,147),(4,10,49,53,147))),
    27: (((4,26,221,307,4008),(21,22,42,341,4008)),
         ((3,12,99,473,7668),(3,62,353,397,7668),(4,62,353,397,7668))),
}


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def prime(n):
    return n >= 2 and all(n % j for j in range(2,isqrt(n)+1))


def left(k):
    # 0,...,k is a forward transitive chain. The last label is the new root.
    root = k+1
    masks = []
    for i in range(k+1):
        later = sum(1 << j for j in range(i+1,k+1))
        masks.append(later | ((1 << root) if i else 0))
    return masks+[1]


def core(k, port, root=0):
    A = left(k)
    return flip(join(A,dual(port)), k+1, len(A)+root)


def delta_edges(before, after):
    return [(i,j) if before[i] >> j & 1 else (j,i)
            for i,j in combinations(range(len(before)),2) if (before[i]^after[i]) >> j & 1]


def prefixes(board, root):
    vertices = [i for i in range(len(board)) if i!=root]
    return tuple(sum(all(board[a] >> b & 1 for a,b in zip((root,)+p,p))
                     for p in permutations(vertices,k)) for k in range(4))


def rooted_fives(board, vertex):
    return sum(all(board[a] >> b & 1 for a,b in zip((vertex,)+p,p+(vertex,)))
               for p in permutations([i for i in range(len(board)) if i!=vertex],4))


def ranked_suffix(base, size, ranks):
    # The same external labels 0...len(ranks)-1 within the suffix stay marked.
    free = iter(i for i in range(1,size+1) if i not in ranks)
    assigned = list(ranks) + list(free)
    require(sorted(assigned)==list(range(1,size+1)), "rank permutation")
    smaller = [0]*(size+1)
    bits = 0
    for r,label in sorted((r,label) for label,r in enumerate(assigned)):
        smaller[r] = bits
        bits |= 1 << label
    return join(base,[smaller[r] for r in assigned])


def indices(board, vertices):
    return tuple(1+board[v].bit_count() for v in vertices)


def run():
    require([rooted_profile(p,0) for p in PORTS] == list(PROFILES), "exact rooted ports")
    require([prefixes(p,0) for p in PORTS]==[(1,3,5,11),(1,3,6,16),(1,3,9,25),
                                             (1,3,10,27),(1,3,11,26)], "pentagon transport")
    require(delta_edges(dual(UP1),dual(UP2)) == list(REPAIR_ARCS), "five upper arcs")
    for k in (1,2,3,4,6):
        require(rooted_profile(left(k),k+1)==(2**k+1,2**k+1,1), "left profile")
    for k,(low,up) in MARKS.items():
        p = 160*2**k+153
        values = (p-2,p,7*p-14,7*p-12,7*p)
        rows = low+up
        counts = tuple((h+r)*(2**k+1)-e for h,r,e in PROFILES)
        require(counts==values, "five joins")
        require(prime(p) and (prime(p-2) == (k in (4,10))), "primality by trial division")
        require(all(min(v)>=2 and len(set(v))==5 and
                    2*sum(comb(j+1,3) for j in v)+1 == H for v,H in zip(rows,values)),
                "five positive rows")
        stages=[]
        for i,(port,target) in enumerate(zip(PORTS,rows)):
            board = core(k,port)
            if k==4:
                require(hamilton_count(board)==counts[i], "ordinary independent subset DP")
            cap = low[0][-1] if i<2 else up[0][-1]-(k+9)
            exterior = target if i<2 else target[:-1]
            marks = tuple(len(board)+x for x in range(len(exterior))) + (() if i<2 else (0,))
            host = ranked_suffix(board,cap,exterior)
            require(indices(host,marks)==target, "fixed physical marks")
            if i>=3:
                stages.append(host)
        before, after = stages
        require(sum((a^b).bit_count() for a,b in zip(before,after))==2*6,"six physical flips")
        if k==4:
            rooted = [rooted_fives(core(k,q),0) for q in PORTS]
            require(rooted == [comb(k+1,3)+3*k+m for m in (5,6,9,10,11)],
                    "five physical pentagon counts at the common left vertex")
            print("Actual pentagons through the left outneighbor at k=4:", rooted)
        print("k, lower and upper heights, upper host order:",k,values,len(after))

    # Second family accepts any left port; profiles must agree coordinatewise.
    donor = (
        (5,"110111110111101111110"),
        (7,"111011111110011111111111111011111010"),
        (7,"110111111110001111111110111111111110"),
    )
    forms = []
    for idx, word in donor:
        n = (1+isqrt(1+8*len(word)))//2
        board = [0]*n
        for (u,v),bit in zip(combinations(range(n),2),word):
            a,b = (u,v) if bit=="1" else (v,u)
            board[a] |= 1<<b
        forms.append((rooted_profile(board,idx),prefixes(board,idx)))
    require([h for h,t in forms]==[(49,49,13),(343,343,103),(343,343,91)],"unrestricted left")
    require(forms[1][1]==(1,1,3,7) and forms[2][1]==(1,1,4,12),"unrestricted pentagons")
    print("Proportional right ports and the pentagon transfer verified.")


if __name__=='__main__':
    run()
