# The hard nonagon and an infinite perfect-code fill family

The distance-three nonagon from [the nonagon census](gilbreath_tensor_nonagon_orbits_and_full_board_fill_costs_20261212.md) is the ternary Hamming code
`(u,v,u+v,2u+v)`, where u,v are taken mod 3. Its minimum fill has 15 triangles and exactly **108** minimum fills in its tensor chart. By [the top retraction](gilbreath_tensor_top_retraction_all_minimum_fills_20261212.md), the count is the same in the full comparison board.

## Affine-plane characterization

The nine Hamming balls of radius one partition the 81 words. Call a displaced word an error in its unique displaced coordinate from its codeword. A line not containing a codeword and parallel to direction j has precisely one error of each of the other three directions. Indeed, relative to the two-coordinate syndrome, an affine line along a parity-check column which misses zero intersects each of the other projective directions once.

In a 15-fill equality in the distance-three bound forces one boundary line per codeword, followed by a disjoint partition of the 18 auxiliary points into six other lines. If n_j boundary lines and m_j other lines have direction j, count all errors in that direction: 2n_j=6-m_j. In particular n_j<=3 and at least one equals 3. For an axis with n_j=3 no auxiliary line is parallel to it. In a fiber of this axis containing a of the three selected codewords, there are 3-a auxiliary lines, each carrying one error in that axis. If c words in that fiber are marked along some other axis, their 2c errors demand 2c<=3-a. This rules out a=2. If the heavy marks were distributed 1,1,1, the two light marks in any fiber would have distinct axes, and the two auxiliary lines there would be parallel along the remaining axis. For both selected errors of a light mark to lie on those parallels, their fixed-coordinate codes would have to differ only in that light mark's chosen direction. Two different choices make this impossible. Thus all three heavy marks lie in one fiber. They cannot do this for two axes, since their fibers would meet in one codeword.

Normalize this axis to the first and its heavy fiber to u=0 (projective symmetry on the parity-check columns and code translations). In each other fiber the three light marks assign the three light directions once each. The six permutations can be checked on a 27-point slice: the admissible choices at u=1 are the three even permutations, and those at u=2 are the three odd permutations (with the listed code and increasing v). The two fibers are independent. Thus there are 4*3*3*3=108 fills. The replay below checks existence and uniqueness of the auxiliary partition, without requiring the affine-plane argument for the count.

## Ternary Hamming codes of all ranks

Use one nonzero column per projective point of PG(d-1,3), d>=2, to make the parity-check matrix. Its kernel C has length n=(3^d-1)/2, size M=3^(n-d), and minimum Hamming distance three, since two distinct columns are never proportional. Regard each word as a binary pure-tensor flag.

The **exact minimum fill is 5M/3**. To construct one, fix a projective line of four columns and freeze every other coordinate. The nonempty fibers of C are translates of the length-four ternary code above, because the four columns span a two-dimensional space and their four-coordinate kernel has size nine. Fill these independent fibers with 15 triangles each. This also proves that the full flag boundary has XOR zero, without any hypothesis about the ambient field.

In any fill of a distance-three boundary, a triangle contains at most one boundary point. Its two auxiliaries cannot be among the auxiliaries of any other boundary-bearing triangle: different boundary words have disjoint radius-one balls, and distinct lines through a single point have no other point in common. If b triangles meet the boundary, b>=M and the remaining triangles must cover all 2b distinct auxiliaries at least once. Thus the fill costs at least b+ceil(2b/3), as required. This proof does not require the boundary to be a circuit.

For any fixed projective line there are 108^(M/9) distinct minimum fills constructed this way. Different choices of projective line yield disjoint constructed families: every constructed fill uses each of the four directions of its selected line, and no others.

## Replay for the nonagon
```python
from itertools import product
from collections import Counter

V=list(product(range(3), repeat=4))
num={x:i for i,x in enumerate(V)}
def mask(S): return sum(1<<num[x] for x in S)

C=[(u,v,(u+v)%3,(2*u+v)%3) for u,v in product(range(3),repeat=2)]
B=mask(C)
lines=[[mask([x[:j]+(c,)+x[j+1:] for c in range(3)])
        for j in range(4)] for x in V]
inner=[[y for y in row if not y&B] for row in lines]

def partitions(m):
    if not m:return 1
    options=None
    q=m
    while q:
        i=(q&-q).bit_length()-1;q&=q-1
        good=[y for y in inner[i] if y&m==y]
        if not good:return 0
        if options is None or len(good)<len(options):options=good
    return sum(partitions(m^y) for y in options)

freq=Counter()
for axes in product(range(4),repeat=9):
    m=0
    for x,j in zip(C,axes):m^=lines[num[x]][j]^(1<<num[x])
    n=partitions(m)
    if n:
        assert n==1
        loads=Counter(axes)
        h=next(j for j in loads if loads[j]==3)
        assert sorted(loads.values())==[2,2,2,3]
        assert len({x[h] for x,j in zip(C,axes) if j==h})==1
        freq[h]+=1
assert freq=={0:27,1:27,2:27,3:27}
```
