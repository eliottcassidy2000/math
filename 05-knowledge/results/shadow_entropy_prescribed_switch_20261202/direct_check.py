"""Literal six-site enumeration for the -17 shadow one-arc spectrum."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chanpak_absolute_entropy_27_31_33"))
from geometry_check import cut_entropy

N = 6
PAIRS = tuple(combinations(range(N), 2))
PAIR_INDEX = {edge: i for i,edge in enumerate(PAIRS)}
FULL = (1 << len(PAIRS))-1
PROTOTYPES = (1, 7, 11, 21, 31)
Q = 65537


def check(test, label):
    if not test:
        raise ValueError(label)


def mask_from_arcs(arc):
    return sum(1 << k for k,(i,j) in enumerate(PAIRS) if arc(i,j))


def has(mask,i,j):
    if i < j:
        return (mask >> PAIR_INDEX[i,j]) & 1
    return 1-((mask >> PAIR_INDEX[j,i]) & 1)


def marked_board(marked):
    signs = [(marked & ((1 << i)-1)).bit_count() % 2 for i in range(N)]
    return mask_from_arcs(lambda i,j: 1 ^ signs[i] ^ signs[j])


def return_board(d):
    points = [(d*pow(61090,i,Q)) % Q for i in range(N)]
    return mask_from_arcs(lambda i,j: 0 < (points[j]-points[i]) % Q <= Q//2)


def conjugate(mask,perm):
    return mask_from_arcs(lambda i,j: has(mask,perm[i],perm[j]))


def raw(mask):
    rows = [sum(1 << j for j in range(N) if i!=j and has(mask,i,j)) for i in range(N)]
    return bytes(cut_entropy(rows,s) for s in range(1,32))


def heights():
    result = [0]*(FULL+1)
    for path in permutations(range(N)):
        occupied = positive = 0
        for i,j in zip(path,path[1:]):
            bit = 1 << PAIR_INDEX[min(i,j),max(i,j)]
            occupied |= bit
            if i<j:
                positive |= bit
        free = FULL ^ occupied
        sub = free
        while True:
            result[positive | sub] += 1
            if sub == 0:
                break
            sub = (sub-1) & free
    return result


def profile(mask, H, shadow):
    orbit = frozenset((mask,FULL ^ mask))
    sym = [p for p in permutations(range(N)) if conjugate(mask,p) in orbit]
    def fixed(edge):
        return all(tuple(sorted((p[edge[0]],p[edge[1]]))) == edge for p in sym)
    return (H[mask], len(sym),
            [H[mask ^ (1 << i)] for i in range(len(PAIRS))],
            [i for i in range(len(PAIRS)) if (mask ^ (1 << i)) in shadow],
            [i for i,e in enumerate(PAIRS) if fixed(e)])


@lru_cache(None)
def paths(mask,vertices):
    return tuple(p for p in permutations(vertices) if all(has(mask,i,j) for i,j in zip(p,p[1:])))


def factors(mask,source,sink):
    """Counts of old paths with source immediately before sink on each subset cut."""
    rest = [i for i in range(N) if i not in (source,sink)]
    terms = []
    for s in range(1 << len(rest)):
        left = tuple(i for k,i in enumerate(rest) if s >> k & 1)
        right = tuple(i for k,i in enumerate(rest) if not (s >> k & 1))
        ends = sum(p[-1] == source for p in paths(mask,left+(source,)))
        starts = sum(p[0] == sink for p in paths(mask,(sink,)+right))
        terms.append((ends,starts))
    return terms


def shortest_address(mask, candidate_tables):
    """Shortest set of readings separating mask from all distinct candidate tables."""
    own = raw(mask)
    diffs = [sum(1 << i for i,(a,b) in enumerate(zip(own,key)) if a!=b)
             for key in candidate_tables if key != own]
    minimal = []
    for d in sorted(set(diffs),key=int.bit_count):
        if not any(e & d == e for e in minimal):
            minimal.append(d)
    for size in range(1,len(own)+1):
        for positions in combinations(range(len(own)),size):
            chosen = sum(1 << i for i in positions)
            if all(chosen & d for d in minimal):
                return tuple((1+i,own[i]) for i in positions)
    raise ValueError("No address")


def main():
    H = heights()
    by_mask = {}
    for d in range(1,32769):
        by_mask.setdefault(return_board(d),d)
    shapes = {}
    for marked in PROTOTYPES:
        for p in permutations(range(N)):
            mask = conjugate(marked_board(marked),p)
            for b in (mask,FULL ^ mask):
                check(shapes.setdefault(b,marked) == marked,"overlapping shapes")
    check(set(shapes) == by_mask.keys(),"clock family mismatch")
    # Scan representatives of all converse pairs even without a shadow promise.
    tables = {}
    for b in range((FULL+1)//2):
        tables.setdefault(raw(b),[]).append(b)
    shadows = {raw(b) for b in shapes}
    check(len(shapes)==3840 and len(shadows)==1920 and
          all(len(tables[key])==1 for key in shadows),"entropy-fiber test")
    shell = Counter(b ^ (1 << i) for b in shapes for i in range(15)
                    if (b ^ (1 << i)) not in shapes)
    multiplicities = Counter(shell.values())
    check(multiplicities == {1:11520,3:7680},"single-flip repair counts")
    print("six-site shell by repair multiplicity",sorted(multiplicities.items()))
    farther = {b ^ (1 << i) for b in shell for i in range(15)} - shapes.keys() - shell.keys()
    check(len(farther)==9728 and len(shapes)+len(shell)+len(farther)==32768,
          "distance-two shell")
    counts = Counter(H[b] for b in farther)
    check(counts[13]==counts[31]==1440 and
          set(H)-{H[b] for b in shapes.keys()|shell.keys()} == {13,31},
          "two exceptional prime targets")
    check({H[b] for b in shell}=={3,5,9,11,15,19,25,27,29,33,37,43},
          "one-edit height detector")
    for d,e,f,intermediate,target in ((2,(0,1),(3,5),5,13),(1,(0,1),(2,4),33,31)):
        first = return_board(d) ^ (1 << PAIR_INDEX[e])
        last = first ^ (1 << PAIR_INDEX[f])
        check((H[first],H[last])==(intermediate,target),"two-edit prime address")
    print("distance two",len(farther),"height counts",sorted(counts.items()))
    for marked in PROTOTYPES:
        mask = marked_board(marked)
        print("shape",marked,profile(mask,H,shapes))
        for k,(i,j) in enumerate(PAIRS):
            revised = mask ^ (1 << k)
            actual = []
            expected = []
            for four in combinations(range(N),4):
                degrees = sorted(sum(has(revised,x,y) for y in four if x!=y) for x in four)
                if degrees in ([0,2,2,2],[1,1,1,3]):
                    actual.append(four)
                if i in four and j in four and sum(i<x<j for x in four)==1:
                    expected.append(four)
            check(actual == expected and (not actual) == (revised in shapes),
                  "alternating quartet formula")
    mask = return_board(1)
    print("d=1",mask,"shape",shapes[mask],"table",list(raw(mask)),profile(mask,H,shapes))
    for pool,expected in (
        (shadows,((11,6),(14,5),(19,6),(21,6))),
        (tables,((3,4),(13,4),(14,5),(21,6),(22,6),(24,2))),
    ):
        address = shortest_address(mask,pool)
        check(address == expected,"complete-board address")
        print("d=1 complete-board address",address)
    target_mask = return_board(3)
    target_pair = PAIR_INDEX[1,4]
    revised = target_mask ^ (1 << target_pair)
    check(H[target_mask] == 23 and H[revised] == 17 and by_mask[revised] == 1846 and
          sum(H[target_mask ^ (1 << k)] == 17 for k in range(15)) == 1,
          "target-prime intervention")
    print("d=3",target_mask,"shape",shapes[target_mask],profile(target_mask,H,shapes))
    for pool,require_source_height,expected in (
        (tables,True,((10,3),(18,4),(26,2),(28,3))),
        (shadows,False,((10,3),(26,2),(28,3))),
    ):
        bad = {key for key in pool if any(H[b ^ (1 << target_pair)] != 17 or
               (require_source_height and H[b] != 23) for b in tables[key])}
        check(raw(target_mask) not in bad,"target table is genuinely diagnostic")
        address = shortest_address(target_mask,bad)
        check(address == expected,"minimum target address")
        print("d=3 target address",address)
    for d in (1,3,1846):
        depth = 2**56
        x = depth*((d*pow(depth,-1,Q))%Q)-17
        start = x
        residues = []
        for j in range(N):
            residues.append(x%Q)
            if j+1 < N:
                for _ in range(7):
                    val = 3*x+1
                    x = val//(val & -val)
        literal = mask_from_arcs(lambda i,j: 0 < (residues[j]-residues[i])%Q <= Q//2)
        check(literal == return_board(d),"literal positive trajectory")
        print("positive start",d,start)
    for source in (mask,target_mask,*(marked_board(m) for m in PROTOTYPES)):
        for k,(i,j) in enumerate(PAIRS):
            if not has(source,i,j):
                i,j = j,i
            old = sum(a*b for a,b in factors(source,i,j))
            new = sum(a*b for a,b in factors(source,j,i))
            check(H[source]+new-old == H[source ^ (1 << k)],"factor identity")
            if source == mask:
                print("d=1 pair", i,j,"lost",old,"gained",new)
            if source == target_mask and k == target_pair:
                check((i,j,old,new) == (4,1,7,1),"target path exchange")
                print("d=3 target pair",i,j,"lost",old,"gained",new)
    print("height maximum",max(H),"all heights",sorted(set(H)))
    check(set(H)=={1,3,5,9,11,13,15,17,19,23,25,27,29,31,33,37,41,43,45},
          "six-site height spectrum")


if __name__ == "__main__":
    main()
