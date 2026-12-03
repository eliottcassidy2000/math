"""Verify the rooted classification, two polynomial-in-2^k joins, and marked boards."""
from collections import Counter
from itertools import combinations, permutations
from math import comb, isqrt
from pathlib import Path
import sys

BASE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BASE / 'prime_transport_fifth_repair_20261203'))
from repair_family import (dual, flip, indices, join, prefixes, prime, ranked_suffix,
                           require, rooted_fives, rooted_profile)
from abc_crossings import fib_test
from lift_check import hamilton_count, strong

# Right factors in dual coordinates. Each row is (root, lexicographic arc word).
RIGHT = (
    (6, '1100011111101111011111110101'),
    (6, '1111111110111110111101111110'),
    (7, '110100111111011111111111111111111010'),
    (7, '111011111110011111111111111011111010'),
    (7, '110111111110001111111110111111111110'),
)
EXPECTED = ((401,539,35),(49,49,13),(343,343,105),(343,343,103),(343,343,91))
MARKS = {
    7: ((2,9,14,38,328),(7,8,19,37,328),(30,72,97,216,618),
        (3,43,103,217,618),(4,43,103,217,618)),
    11: ((14,21,28,68,827),(6,18,24,69,827),(42,47,85,316,1578),
         (3,40,50,318,1578),(4,40,50,318,1578)),
}


def decode(word):
    n = (1+isqrt(1+8*len(word)))//2
    require(n*(n-1)//2 == len(word), 'arc word length')
    t = [0]*n
    for (i,j),bit in zip(combinations(range(n),2),word):
        u,v = (i,j) if bit == '1' else (j,i)
        t[u] |= 1<<v
    return t


def shift_labels(board, old_indices):
    return [sum((board[i]>>j & 1)<<v for v,j in enumerate(old_indices))
            for i in old_indices]


def right(i):
    board = decode(RIGHT[i][1])
    if i == 4:
        board = shift_labels(board, (0,1,2,4,3,5,6,7,8))
    return board


def branch_sites(m):
    return [j+1 for j in range(m.bit_length()) if m>>j & 1]


def spine(m, size):
    sites = set(branch_sites(m))
    t = [sum(1<<j for j in range(i+1,size)) for i in range(size)] + [0]
    for i in range(size):
        if size-1-i in sites:
            t[-1] |= 1<<i
        else:
            t[i] |= 1<<size
    return t


def spine_profile(m):
    correction = sum(1 if t-s == 1 else 1<<(t-s-2)
                     for s,t in combinations(branch_sites(m),2))
    return 1+2*m-2*correction, 1+2*m, 1


def classification_test():
    states = 0
    for n in range(1,6):
        edges = n*(n-1)//2
        for mask in range(1<<edges):
            board = decode(format(mask, f'0{edges}b')) if edges else [0]
            for a in range(n):
                h,r,e = rooted_profile(board,a)
                others = [i for i in range(n) if i != a]
                degrees = [(board[i] & ~(1<<a)).bit_count() for i in others]
                ends = Counter(path[-1] for path in permutations(others) if path and all(
                    board[u]>>v & 1 for u,v in zip(path,path[1:])))
                exits = [i for i in others if board[a]>>i & 1]
                separated = sum(ends[i] for i in exits)
                require(r-h>=len(exits)*(len(exits)-1)+separated, 'quadratic cover bound')
                require((r==h)==(len(exits)<=1 and separated==0), 'all equality roots')
                chain = sorted(degrees)==list(range(n-1))
                last = others[degrees.index(0)] if chain and others else None
                template = (chain and board[a].bit_count()<=1 and
                            (last is None or not (board[a]>>last & 1)))
                require((r==h and e==1)==template, 'root classification')
                states += 1
    for n in range(1,8):
        for m in range(1<<(n-1)):
            require(rooted_profile(spine(m,n),n)==spine_profile(m), 'spine formula')
    print('Rooted labelled controls through order five:',states)


def impossible_lower_donor():
    responses = set()
    for n in range(1,7):
        free = [(i,j) for i,j in combinations(range(n),2) if j>i+1]
        for orientation in range(1<<len(free)):
            board = [1<<(i+1) if i+1<n else 0 for i in range(n)]
            for bit,(i,j) in enumerate(free):
                u,v = (i,j) if orientation>>bit & 1 else (j,i)
                board[u] |= 1<<v
            if strong(board) and hamilton_count(board)==15:
                responses.update(rooted_profile(board,i)[1] for i in range(n))
    require(responses=={15,18,19,21,23,29,40,45,57,59,63}, 'Busch-bounded strong cores')
    print('All responses of a rooted strong 15-path core:',sorted(responses))


def main():
    classification_test()
    impossible_lower_donor()
    require(tuple(rooted_profile(right(i),r) for i,(r,w) in enumerate(RIGHT))==EXPECTED,
            'five right port profiles')
    require([prefixes(right(i),RIGHT[i][0])[:3] for i in (2,3,4)]==
            [(1,1,3),(1,1,3),(1,1,4)], 'rooted pentagon transfer')
    for k,markrows in MARKS.items():
        p = 92120*(1<<k)-9519
        require(prime(p) and fib_test(p) and prime(p-2)==(k==7), 'prime and Fibonacci tests')
        n = 10+k
        w = n-1-(k+2)
        heights = (p-2,p,7*p-14,7*p-12,7*p)
        upper = []
        cap_low = max(max(row) for row in markrows[:2])
        for i,rows in enumerate(markrows):
            m = (49 if i==0 else 470)<<k
            a = spine(m,n)
            h,r,e = spine_profile(m)
            H,B,E = EXPECTED[i]
            require(h*H+r*B-e*E==heights[i], 'join height')
            core = flip(join(a,dual(right(i))),n,len(a)+RIGHT[i][0])
            cap = rows[-1]-(k+12) if i>=2 else cap_low
            exterior = rows[:-1] if i>=2 else rows
            host = ranked_suffix(core,cap,exterior)
            marks = tuple(len(core)+j for j in range(len(exterior)))+((w,) if i>=2 else ())
            require(indices(host,marks)==rows and len(set(rows))==5 and min(rows)>=2,
                    'fixed vertices and distinct positive rows')
            require(2*sum(comb(j+1,3) for j in rows)+1==heights[i], 'Pollock height')
            if i in (3,4):
                upper.append((core,host))
        (core0,up0),(core1,up1) = upper
        arc_edits = [(i,j) for i in range(len(up0)) for j in range(i+1,len(up0))
                     if (up0[i]^up1[i])>>j & 1]
        require(len(arc_edits)==4 and sum(j<len(core0) for i,j in arc_edits)==3,
                'three core flips and one suffix flip')
        pc = (rooted_fives(core0,w), rooted_fives(core1,w))
        require(pc[1]==pc[0]+1, 'marked physical pentagon')
        require(max(Counter(row.bit_count() for row in core1).values())<7,
                'no seven-cycle automorphism on degree classes')
        print('k, p, five heights, upper host size, pentagons, flip sites:',
              k,p,heights,len(up0),pc,arc_edits)


if __name__=='__main__':
    main()
