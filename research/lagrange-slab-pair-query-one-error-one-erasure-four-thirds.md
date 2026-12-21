# One error plus one erasure costs exactly four reads per three slab names

Use the [marked parity-slab distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-parity-fcc-bcc-metagraph-leaf-symmetry.md) and [Littlewood's one-lie pair-query budget](https://github.com/eliottcassidy2000/math/blob/15563c61621681bf9fef19a080f53341586d5ec4/research/littlewood-hypersimplex-all-size-local-edge-one-lie-budget.md). Only **local exchange edges** are queried, so each asks membership of the hidden coordinate in a pair of names. We do not allow richer nonlocal queries in larger slabs. Compare the archived [4/3 lattice atlas](https://github.com/eliottcassidy2000/math/blob/4f0dc9603359b757d4ea91b276afb054845f81d9/05-knowledge/results/hexagonal_four_thirds_pollock_cubic_prime_gate_20261208.md): the rate here comes from a 2-versus-4 degree split, not the lattice reciprocal scale.

**Exact fixed budgets for one wrong reply and one announced erased reply:** for n even and n≥6 the hidden name alone takes ceil(4n/3) reads. If a global inversion of replies is also unknown, the same count works for n≥10, but six names take ten reads and eight names take twelve. All the upper bounds use simple query graphs, so no repeats of even a logical pair are needed.

## Lower bound for the unsigned task

Use a multigraph of reads, q edges total. Incidence words have pair distance d_u+d_v−2m_uv, which must be at least four. In the signed task they must also have distance at most q−4. The bounds remain valid with any available physical copies.

If a degree-zero name exists, all other degrees are at least four, so q≥2(n−1). If a degree-one name exists, every other degree is at least three and its neighbor is at least five, giving q≥3n/2. Otherwise every degree is at least two. Let x be the number of degree-two names and z the number of names of degree at least four; the remaining n−x−z have degree three. A degree-two name can only query a degree-at-least-four name. Hence total degree is at least
```
2x+3(n−x−z)+max(2x,4z).
```
For fixed x the last two terms attain their continuous lower envelope at z=x/2, if feasible; thus total degree is at least 3n−x/2. It is also at least 4x from the edges incident to degree-two names. Balancing those bounds gives total degree at least 8n/3, as asserted.

## Attaining banks

Append disjoint K_(2,4) blocks (six names, eight reads) to these bases:
- n=6: K_(2,4).
- n=8: three high names A,B,C with edge AB; the five remaining names ask high pairs AB, AC, AC, BC, BC. Each asks two distinct high names, so the actual pair questions are distinct and the high degrees are all four.
- n=10: K_(2,4) disjoint from K4.

All these graphs have required minimum distance four. Their maximum distance is at most eight, so q≥12 also separates global inversions. This covers all larger even orders, starting at ten.

## The signed exceptions

At six names, a nine-read signed bank would require all distances in [4,5]. Their sum from a degree-d name is 18+2d, so d≤3; total degree 18 forces all degrees three. The distances would then all be even and therefore exactly four, contradicting their sum. Any smaller successful bank would remain successful if padded to nine distinct physical positions. With ten reads, K5 plus one isolated name has distances four and six and works.

At eight names, an eleven-read bank would need distances in [4,7]. There are no degrees below two at this budget. The unsigned degree inequality forces either four degree-two names, two degree-three names and two degree-four names, or five degree-two names and three degree-four names. To see exhaustiveness, its lower bound 24−x/2 forces x≥4 and 4x≤22 forces x≤5. If x=4, z=1 would put eight incidences on one high name, and z≥3 uses too much total degree; z=2 gives the first case. If x=5, z≤2 leaves degree at least 10 at the high names plus at least three on another name, exceeding 22; z=3 gives the second. In the first case the high degrees are exhausted by degree-two names, so the two degree-three names could only query each other, making their words equal. In the second case there is only one edge among the three high names, so an unjoined high pair has distance eight. Neither works. The cubic cube graph on eight query names uses twelve edges and has distances four or six, attaining the signed budget.
