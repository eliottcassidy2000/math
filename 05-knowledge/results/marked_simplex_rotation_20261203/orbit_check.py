"""Finite controls for equivariant marking, the digit box, and the two actions on 12 sites."""
from collections import Counter, defaultdict
from itertools import combinations_with_replacement, permutations, product
from math import comb, prod


def cycles(permutation):
    seen = set()
    result = []
    for i in range(len(permutation)):
        if i not in seen:
            cycle = []
            while i not in seen:
                cycle.append(i)
                seen.add(i)
                i = permutation[i]
            result.append(cycle)
    return result


def simplex_filter():
    # Explicitly enumerate all fixed multisets and stable masks for each relabeling.
    for d in range(2, 6):
        for n in range(1, 4):
            rows = list(combinations_with_replacement(range(d+n), d))
            for action in permutations(range(d)):
                perm = action + tuple(range(d, d+n))
                fixed = [row for row in rows
                         if tuple(sorted(perm[i] for i in row)) == row]
                marked_cycles = cycles(action)
                naive = corrected = 0
                for choices in product((False, True), repeat=len(marked_cycles)):
                    missing = [cycle for cycle, off in zip(marked_cycles, choices) if off]
                    disabled = {i for cycle in missing for i in cycle}
                    allowed = sum(disabled.isdisjoint(row) for row in fixed)
                    naive += (-1)**len(disabled)*allowed
                    corrected += (-1)**len(missing)*allowed
                full = sum(set(range(d)).issubset(row) for row in fixed)
                assert corrected == full == 1
                if all(len(cycle)%2 for cycle in marked_cycles):
                    assert naive == corrected
                if sorted(map(len, marked_cycles)) == [1]*(d-2)+[2]:
                    assert (naive+1)//2 == 1+comb(n+d-1, 2)
    print('Signed multisets: each permutation verified at 2..5 marks, 1..3 old labels.')


def subset_orbit_histogram(group):
    n = len(group[0])
    representatives = set()
    for mask in range(1 << n):
        images = [sum(1 << p[i] for i in range(n) if mask >> i & 1) for p in group]
        representatives.add(min(images))
    return Counter(mask.bit_count() for mask in representatives)


def twelve_sites():
    # Each translation acts regularly on a 3-by-3 board or on four line quotients.
    g1, g2 = [], []
    for a,b in product(range(3), repeat=2):
        g1.append([3*((i+a)%3)+(j+b)%3 for i,j in product(range(3),repeat=2)]
                  + [9,10,11])
        g2.append([3*i+(j+shift)%3 for i,shift in enumerate((a,b,a+b,a-b))
                   for j in range(3)])
    def forward(x,y):
        block_x, i = divmod(x,3)
        block_y, j = divmod(y,3)
        if block_x==block_y:
            return (j-i)%3==1
        if 3 in (block_x,block_y):
            return block_y==3
        return (block_y-block_x)%3==1
    for group in (g1,g2):
        for perm in group:
            assert all(forward(perm[i],perm[j])==forward(i,j) for i,j in product(range(12),repeat=2))
            fixed = [j for j in range(12) if perm[j]==j]
            if len(fixed)==3:
                assert all(sum(forward(i,j) for j in fixed)==1 for i in fixed)
    hist = subset_orbit_histogram(g1)
    assert hist == subset_orbit_histogram(g2)
    for i in range(9):
        assert sorted(map(len,cycles(g1[i]))) == sorted(map(len,cycles(g2[i])))
    assert [sum(all(g[j]==j for g in group) for j in range(12))
            for group in (g1,g2)] == [3,0]
    coeff = [comb(12,d) + 8*sum(comb(3,s)*comb(3,j) for s,j in product(range(4),repeat=2)
                                if s+3*j==d) for d in range(13)]
    assert coeff == [9*hist[d] for d in range(13)]
    print('Two twelve-site actions, subset-orbit counts by degree:', [v//9 for v in coeff])


def first_collision():
    for n in range(13):
        by_fixed = defaultdict(list)
        for regular in range(n//9+1):
            for lines in combinations_with_replacement(range(n//3+1),4):
                fixed = n-9*regular-3*sum(lines)
                if fixed<0:
                    continue
                key = tuple(fixed+3*m for m in lines)
                by_fixed[key].append((regular,lines,fixed))
        ambiguous = [v for v in by_fixed.values() if len(v)>1]
        if n<12:
            assert not ambiguous
        else:
            assert len(ambiguous)==1
            assert set(ambiguous[0])=={(1,(0,0,0,0),3),(0,(1,1,1,1),0)}
    print('Enumerated all C3² actions up to group relabeling through 12 sites.')


def simplex_budget():
    capacities = [420//i for i in range(1,8)]
    assert prod(b+1 for b in capacities)==comb(427,7)
    assert sum(capacities)==1089
    assert (sum(b//3 for b in capacities),sum(b%3 for b in capacities)) == (362,3)


def occupancy_threshold():
    def low_coefficients(capacities, degree):
        coeff = [1]+[0]*degree
        for cap in capacities:
            coeff = [sum(coeff[max(0,j-cap):j+1]) for j in range(degree+1)]
        return coeff

    for s in range(2,7):
        caps = [s-1,s+2,s,s-1,s+4]
        main = low_coefficients(caps,s)
        capped = low_coefficients([s-1]*len(caps),s)
        assert main[:s] == capped[:s]
        assert main[s]-capped[s] == sum(b>=s for b in caps)


if __name__ == '__main__':
    simplex_filter()
    occupancy_threshold()
    simplex_budget()
    twelve_sites()
    first_collision()
