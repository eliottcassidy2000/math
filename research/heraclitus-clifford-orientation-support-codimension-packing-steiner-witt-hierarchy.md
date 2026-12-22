# Beyond the Moore rung: exact robust Clifford support banks are packing designs

2026-12-22. Extends [Kaczynski's rainbow support criterion](https://github.com/eliottcassidy2000/math/blob/5fbfd6bf4f19a3cae3236107bca827daef5e4412/research/kaczynski-clifford-chiral-fibers-fixed-support-moore-graph-mondrian.md) and [the exact repeated-support Moore tariff at codimension two](https://github.com/eliottcassidy2000/math/blob/1974fa24be8409f4e592c477457b4bfb09ff280e/research/heraclitus-moore-clifford-orientation-support-repeated-robust-exact-tariff.md). New result: an all-codimension packing law, including literal Fano, Steiner quadruple, and small Witt extremizers.

Assume exact even Clifford Gram rank d=m-s>=2 on m named paths, compatible representation dimension with at least two chiral classes, and trusted Gram. The named d-path support bank uses each support at most once. Let q=2E+F+1 (E wrong readings and F flagged erasures). The prior rainbow characterization with multiplicity is valid here at all d: every partition of the m sites into d nonempty parts must have at least q rainbow supports. A basis-colored Gram gives necessity by proper-support gauge equivalence; a rank-flag coloring gives sufficiency. A full-rank support reads the actual chiral multiplicity, not just a bit.

**Theorem.** For s>=1, at the fault threshold q=s, the exact minimum distinct-support bank is
    binom(m,s) - D(m,s,s−1),
where D is the largest s-uniform packing with no (s−1)-subset repeated (for s=1 take at most one omitted singleton). Its entire optimal omission geometry is that of maximum such packings. At q=s+1 every support is required. At q>s+1 distinct supports cannot suffice. The result is exact for all possible m,d in the stated Clifford setting; no claim about repeated-support optimum for s>2.

## Proof

Index each support by its s-element complement. A partition with one block of size s+1 and all other sites singleton has exactly s+1 rainbow complements: the s-subsets of that block. At q=s at most one may be omitted, precisely the packing condition (since any two distinct s-subsets sharing s−1 points have union of size s+1). Thus it is necessary.

For sufficiency consider an arbitrary partition with nontrivial block sizes b_1,...,b_l>=2, and singleton blocks elsewhere. Their excesses sum to s:
    Σ_i (b_i−1)=s.
A rainbow complement consists of all but one point from each block, so there are P=Π_i b_i candidates, with the retained choices identified by a point of the product of l discrete sets of sizes b_i. Two complement s-subsets differing in just one retained choice share s−1 labels; an omission packing contains no two such. Let b_1=max_i b_i. Projection onto all OTHER retained choices is injective on the omitted candidates. At most P/b_1 are missing. Thus the number of surviving candidates is at least
    (b_1−1) Π_(i>1) b_i
    >= (b_1−1) [1+Σ_(i>1)(b_i−1)]
    >= Σ_i (b_i−1)=s.
This proves sufficiency for every partition, including those with numerous nontrivial blocks. For q=s+1, the one-block partition forces every complement that it contains selected; any complement extends to such a block since d>=2. The full bank works, because P>=1+s for every partition. For q>s+1 the same one-block partition proves impossibility. Therefore at q=s one has a bijection between packing geometry and every optimal robust bank.

## Classical design rungs

The counting bound D(m,s,s−1)<=binom(m,s−1)/s is attained iff the omitted sets form a Steiner S(s−1,s,m). The proof is simply counting covered (s−1)-sets. Thus:
- s=2: q=2, matching omission, as in the robust Moore result.
- s=3: m is odd; D(m,3,2) is maximum partial Steiner triple number. By [Spencer's maximal consistent triple theorem](https://doi.org/10.1016/S0021-9800(68)80023-7) (see also [the primary extremal tuple result, Theorem 4](https://msp.org/pjm/1968/26-1/pjm-v26-n1-p15-s.pdf)), D=m(m−1)/6 for m≡1 or3 mod6, and (m(m−1)−8)/6 for m≡5 mod6. The latter corresponds to a four-cycle leave; the pair-count divisibility forces at least four uncovered pairs since the leave is Eulerian. At m=7,d=4, q=3 the Fano plane omits 7 of 35 and gives exactly 28 support reads. At m=9,d=6 it is 84−12=72, and at m=5,d=2 it is 10−2=8.
- s=4: q=4, m even; by [Hanani's quadruple systems theorem](https://doi.org/10.4153/CJM-1960-013-3), m≡2,4 mod6 admits S(3,4,m); min bank is binom(m,4)−binom(m,3)/4. At m=8,d=4: 70−14=56 with the 14 affine planes of F2³ omitted. At m=10,d=6: 210−30=180. Other m exact via the packing number, not automatically a Steiner design.
- s=5,m=11,d=6,q=5: the Steiner S(4,5,11) (derived from small Witt S(5,6,12), for which see [Havlicek's constructive proof](https://ems.press/content/serial-article-files/45166)) omits 66 of 462, so bank 396.
- s=6,m=12,d=6,q=6: small Witt S(5,6,12) omits 132 of 924, so bank 792.
These are literal identities for trusted-Gram orientation support fault tolerance. They do not suggest these design parameters solve the noiseless Moore-57 problem.

## Small tests and the new noiseless extremal family

At s=3 the complement hypergraph in the noiseless case q=1 must avoid a complete four-vertex 3-hypergraph, the six triples choosing two of a three-set and one of a disjoint two-set, and the eight triples choosing one from each of three disjoint pairs (the 3-uniform octahedron). For q=2 allow at most two of the four triples in each four-set; this also enforces the triple-plus-pair partition's four-omission cap by treating each of the two points separately. The three-pair case additionally forbids every seven-of-eight octahedral pattern. These conditions are exact, but their extremal numbers are not evaluated here. At q=3 the packing law makes the entire extremum classical. For m=5,d=2, exhaustive enumeration of all 2^10 distinct omission sets gives minimum bank 4,5,8,10 at q=1,2,3,4: respectively connected graph, 2-edge-connected graph, maximum triple packing complement, and full bank. General partition proof needs no finite extrapolation.

## Archive routes
- [Steiner packing threshold in the two-lie one-erasure boundary-spike model](https://github.com/eliottcassidy2000/math/commit/7698ba29b599dd09b1934221aebc9e905a1d3bdd) moves from cubically many omissions to pair-disjoint triples under one additional fault. Here the exact rank deficit s sets an all-order packing threshold; this is a different named oracle.
- [Steiner quadruple conductor-cancellation extremizer](https://github.com/eliottcassidy2000/math/commit/ae884bd3973a8b679e1d4121edd76c494089e9eb) uses precisely the same 14 affine-plane omission sets on eight sites, but measures an alternating signed conductor coefficient rather than robust orientation coverage.
- [Pair design in Witt lift four-cuts](https://github.com/eliottcassidy2000/math/commit/2e587cca9f63c8ae579f3e9d7f91a6b51d23cf36) distinguishes exact shared subset incidence from merely equal marginal counts. The robust theorem identifies the literal missing (s−1)-subset repetition, explaining why a design and not simply a cardinality is optimal.

No global shtuka, Moore existence resolution, or assertion about arbitrary repeated/mixed physical measurements.
