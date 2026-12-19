# Erdős #367/#935: sharp translation banks for primitive gap one

Apply the [span-16 order-six stencil and its exact primitive-gap law](https://github.com/eliottcassidy2000/math/blob/d08f2c8905193a7b06d3d313ac0f8fd88c3ca647/research/heraclitus-erdos-367-935-sparse-stencil-exact-span-and-primitive-gap.md) from the [Eisenstein stencil discussion](https://github.com/eliottcassidy2000/math/blob/960b14ce36fb9523e55868e0d8b9f8957afd7380/research/hardy-erdos-sixth-order-stencil-eisenstein-span-sixteen.md). Its primitive gap at start x is one precisely when x mod 8 is in {0,1,3,5,7} and x mod 5 is in {0,2,4}. The following results concern a fixed bank of shifts of this one stencil, not arbitrary stencils or abc itself.

## Sharp cardinality
For every integer start n≥1, four fixed trial shifts are necessary and sufficient to guarantee a gap-one identity. A sharp bank is {0,1,4,5}. To guarantee two such identities, exactly seven fixed shifts are needed, for example {0,1,3,4,7,10,14}. Distinct shifts give distinct identities at each start.

At a fixed residue of n mod 8, each surviving shift accounts for only three of the five n mod 5 residues. To cover each residue m times needs at least ceil(5m/3) surviving shifts at that one mod-8 row. Each shift contributes to five of the eight rows, so every fixed bank needs at least ceil(8 ceil(5m/3)/5) trials. This gives four and seven in the two cases; the asserted banks attain the bounds by direct 40-residue replay.

There is a slightly stronger obstruction for multiplicity three: eight shifts would use all 120 available marks, so coverage would have to equal three everywhere. Every mod-8 row then receives exactly five live shifts. Writing a_i for counts of shifts mod 8, the live count for an even row is its one distinguished even column plus the total of the odd columns, and vice versa. Thus all even a_i are equal and all odd a_i equal; the two equations force every a_i=1. At each row the five live shifts must then have all five distinct mod-5 values. Indeed the excluded mod-5 labels form a translate of a fixed two-set, and assigning exactly two exclusions to each column on an odd cycle forces multiplicity one at every label. But in an even row the four odd shifts are shared, leaving only one possible mod-5 value for each of the four interchangeable even shifts. Reversing parity now demands that these four equal mod-5 values be distinct. Hence the three-hit bank needs at least nine shifts.

## Sharp padding independently of bank size
If shifts must lie in a consecutive interval of length L, reading all L is optimal for guaranteed multiplicity. Let L_m be the least length guaranteeing m gap-one identities. For m=1,…,15 the exact minimal lengths are
```
6, 8, 10, 15, 17, 19, 24, 25, 27, 29, 32, 35, 37, 39, 40.
```
For all m≥1, L_(m+15)=40+L_m, since any 40 consecutive starts contribute exactly 15 and removing one period subtracts exactly 15 from the minimum coverage. In particular, two identities are guaranteed in an enclosing consecutive block of 24 terms (offsets 0 through 23). No shorter enclosing block can guarantee two uses of this stencil. The seven-shift cardinality optimum has looser padding than the eight consecutive shifts.

There is also an exact one-witness tradeoff: with maximum allowed offset D=0,1,2,3,4,5, the worst gap among the best available choices is respectively 400,16,16,4,4,1. The following replay computes every claimed finite test:
```python
from math import gcd
J = [14400//gcd(14400, ((n+1)*(n+8)*(n+15))**2) for n in range(40)]
def coverage(A):
    return min(sum(J[(n+s)%40] == 1 for s in A) for n in range(40))
assert coverage([0,1,4,5]) == 1
assert coverage([0,1,3,4,7,10,14]) == 2
assert [next(L for L in range(1,41) if coverage(range(L)) >= m)
        for m in range(1,16)] == [6,8,10,15,17,19,24,25,27,29,32,35,37,39,40]
assert [max(min(J[(n+s)%40] for s in range(D+1)) for n in range(40))
        for D in range(6)] == [400,16,16,4,4,1]
```
These are unconditional primitive product identities. Their radical bounds remain conditional on abc; in particular two overlapping witnesses do not multiply their radical estimates without controlling repeated prime support.
