"""Hamiltonian counts for independent words before and after a three-cycle.

Site order in the exterior is left chain -> C3 -> right chain. Both port
patterns have the indicated bits on the chains. The first port beats site
0 of C3, the second site 1. C3 is 0 -> 1 -> 2 -> 0.
"""
from pathlib import Path
import sys
from functools import cache
from itertools import permutations, product

STATES = tuple(product(range(3), range(3), range(2)))
INDEX = {s: i for i, s in enumerate(STATES)}


def block_transition(ordered_runs, a, b):
    """Allow any previously read run to continue across this ordered-sum boundary."""
    matrix = [[0] * len(STATES) for state in STATES]
    for i, (left, mid, right) in enumerate(STATES):
        for before, between, after in ordered_runs:
            if between and not mid and not a[between[0]]:
                continue
            if after and not right and not b[after[0]]:
                continue
            end_state = (1 + a[before[-1]] if before else left,
                         1 + b[between[-1]] if between else mid,
                         int(bool(right or after)))
            matrix[i][INDEX[end_state]] += 1
    return tuple(tuple((j,x) for j,x in enumerate(row) if x) for row in matrix)


def cyclic_runs(n=3):
    result = []
    for labels in product(range(3), repeat=n):
        subsets = [[i for i, target in enumerate(labels) if target == j] for j in range(3)]
        parts = [tuple(p for p in permutations(s) if all((y-x)%3 == 1 for x,y in zip(p,p[1:])))
                 for s in subsets]
        result.extend(product(*parts))
    return result


CORE = cyclic_runs()
A, B = (1,0,0), (0,1,0)
MIDDLE = [block_transition(CORE, A, B), block_transition(CORE, B, A)]
SINGLES = [block_transition([((0,),(),()), ((),(0,),()), ((),(),(0,))], (x,), (x,))
           for x in (0, 1)]


def step(vector, matrix):
    out = [0] * len(STATES)
    for value, dest in zip(vector, matrix):
        if value:
            for j, n in dest:
                out[j] += value*n
    return out


@cache
def prefix(word):
    if not word:
        return [1] + [0] * (len(STATES) - 1)
    return step(prefix(word[:-1]), SINGLES[word[-1]])


def run_heights(left, right):
    totals = []
    for m in MIDDLE:
        v = step(prefix(tuple(left)), m)
        for x in right:
            v = step(v, SINGLES[x])
        empty = sum(w for (l,h,r),w in zip(STATES,v) if l != 2 and not h)
        nonempty = sum(w for (l,h,r),w in zip(STATES,v) if l != 2 and h == 1)
        totals.append((empty,nonempty))
    (off0,on0),(off1,on1) = totals
    return off0+on0+on1, off1+on0+on1


@cache
def right_read(word, allow_empty):
    if not word:
        return tuple(int(l!=2 and (h==1 or (not h and allow_empty))) for l,h,r in STATES)
    tail = right_read(word[1:],allow_empty)
    return tuple(sum(k*tail[j] for j,k in row) for row in SINGLES[word[0]])


@cache
def left_read(word):
    v = prefix(word)
    return tuple(tuple(step(v, m)) for m in MIDDLE)


def midpoint(left, right):
    forward, backward = left_read(left)
    return 1 + sum(x*t for x,t in zip(forward,right_read(right, True))) + sum(
        x*t for x,t in zip(backward,right_read(right, False)))

def spectrum(cap):
    found=set()
    for n in range((cap-2).bit_length()):
        for j in range(n+1):
            for bits in product((0,1),repeat=n):
                left,right=bits[:j],bits[j:]
                if (left and not left[0]) or (right and right[-1]):
                    continue
                h=midpoint(left,right)
                if h<=cap:
                    found.add(h)
    return found


if __name__ == '__main__':
    assert run_heights((),())==(11,13)
    assert run_heights((1,0),(1,0))==(547,549)
    assert run_heights((1,0),(1,1,1,0))==(2047,2049)
    found=spectrum(8300)
    assert len(found)==262
    for t,expected in [(28,(12,30)),(496,(468,506)),(8128,(8122,8140))]:
        assert t not in found
        assert (max(x for x in found if x<t),min(x for x in found if x>t))==expected
    print('262 exact midpoints through 8300.')
    if len(sys.argv)>1:
        with Path(sys.argv[1]).open() as table:
            transitive={int(row.split()[0]) for row in table if row.strip()}
        assert len(transitive)==723 and len(found-transitive)==213
        print('213 are absent from the complete transitive-exterior spectrum.')
