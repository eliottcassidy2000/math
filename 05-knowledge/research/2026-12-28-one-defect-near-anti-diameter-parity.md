# One-defect near-anti cycle types, exact incidence weights, and diameter parity

2026-12-28. Follow-up to the [non-involutory physical mark witness](https://github.com/eliottcassidy2000/each-problem/commit/74514174a6e311cfeff2a08c67deff7273f93260). A witness is a labeled tournament T, unordered physical mark e, and vertex permutation π with πT=overline(T) xor e (flip exactly one unordered edge after taking the converse). Count all such triples; this is an incidence measure, NOT uniform on non-self-converse classes or on distinct physical marks.

## 1. Exact classification

On each orbit O of π on unordered vertex pairs, let L be its length and ε=+1 or −1 according as π^L preserves or reverses the endpoints of its representative. Transporting orientations around that orbit requires
\[
\epsilon=(-1)^{L+\#\{\text{defects in }O\}}.
\]
With one mark, exactly one unordered-pair orbit must violate the no-defect condition ε=(−1)^L. Once a valid mark in that orbit is chosen, there are exactly two orientation choices independently on every orbit; walking around it recovers all the others.

For cycles of length a,b the cross-pair orbits have length lcm(a,b), multiplicity gcd(a,b), and ε=+1. Within a cycle of length a, distances below a/2 have orbit length a and ε=+1; the antipodal distance for even a has length a/2, ε=−1. Therefore:
* Each cycle divisible by 4 contributes exactly one bad orbit, its diameter.
* Each odd cycle of length a contributes (a−1)/2 bad internal orbits.
* Each pair of odd cycles of lengths a,b contributes gcd(a,b) bad cross orbits.
* All other contributions are zero.

The complete list is therefore:
1. **Diameter type D:** exactly one cycle divisible by 4; every other nontrivial cycle is 2 mod 4; at most one fixed point. Mark is a diameter of that distinguished cycle.
2. **Fixed-pair type F:** exactly two fixed points, all other cycles 2 mod 4; mark is their edge.
3. **Triangle type C:** exactly one 3-cycle, all other cycles 2 mod 4; mark is any of the three edges within it.

For even n only D (no fixed point) and F occur; for odd n only D (one fixed point) and C occur. All witnesses have the same **vertex permutation sign** (−1)^(floor(n/2)−1), including those of high 2-power order: write each even length as 2a; the number of even cycles has the parity of their half-length sum minus the number of even a. Hence vertex-permutation sign alone cannot distinguish the obstruction.

## 2. Literal diameter parity distinguishes a missing involution

At even n a witness fixes its marked unordered pair iff it is type F. Every such witness gives an involutory witness on the same physical mark: raise π to the odd least common multiple of the odd half-lengths of its nontrivial cycles. (The mark is fixed, so every odd power has the same one-defect equation.) The resulting permutation consists only of transpositions and the two fixed vertices. Conversely any near-anti involution must be F, by the cycle classification. For odd n an involutory witness never exists.

There is an exact per-pair parity receipt. Fix a physical pair (T,e) with at least one witness. Its whole witness set is a coset of Aut(T); the latter has odd order, since any involution would reverse the edge between a transposed pair. If the subset of witnesses fixing e is nonempty, that subset is a coset of Aut(T)_e, also odd. Thus on even n:
\[
\#\{\text{diameter-type witnesses for }(T,e)\}\equiv
[\,\text{no involutory witness for }(T,e)\,]\pmod2.
\]
The identity also gives zero for a pair having no witness if the right side is restricted to the witnessed bank. This is a physical-mark statement, not an inference from the overall permutation sign. In particular the odd-order part of a type F witness cannot be the obstruction; the single even-half-length diameter orbit is the only carrier. It does not assert that a D witness individually implies absence of all F witnesses for the same pair.

## 3. Exact triple counts

For a partition λ=(a_1,...,a_t) of n define
\[
c(\lambda)=\sum_i\lfloor a_i/2\rfloor+\sum_{i<j}\gcd(a_i,a_j),\qquad z_\lambda=\prod_a a^{m_a}m_a!.
\]
For any admissible type its triple count is exactly
\[
\frac{n!}{z_\lambda}\,L_{\rm bad}(\lambda) 2^{c(\lambda)},
\]
where L_bad is a/2 for the one divisible-by-4 cycle, one for fixed-pair type, and three for triangle type. Nonadmissible partitions contribute zero. This follows from the independent orbit orientations, the n!/z choices of permutation, and the exact possible mark positions. It is crucial to include the L_bad factor rather than treating a diameter orbit as one physical edge.

Exact sums (F,D,C, labeled witness triples):
| n | F | D | C |
|---:|---:|---:|---:|
|2|2|0|0|
|3|0|0|12|
|4|96|48|0|
|5|0|480|480|
|6|23040|5760|0|
|7|0|161280|80640|
|8|27740160|2903040|0|
|9|0|191600640|69672960|
|10|158854348800|5109350400|0|
|11|0|878808268800|224811417600|
|12|4287347888947200|42075500544000|0|

Direct enumeration of every orientation and permutation through n=5 agrees, without using the partition classification.

## 4. Rare diameter law for even n; opposite behavior for odd n

For n=2m, compare the leading F type λ_0=(1²,2^(m−1)) with the leading D type λ_1=(4,2^(m−2)). Their orbit counts are m² and m²−2m+2, their centralizer orders are 2^m(m−1)! and 2^m(m−2)!, and the bad orbit lengths are 1 and 2. Relative weight:
\[
w(\lambda_1)/w(\lambda_0)= (m-1)2^{-n+3}.
\]
The first additional F type (1²,6,2^(m−4)) has relative weight (4/3)(m−1)_3 2^(−2n+6), where the descending factorial is used. The first two other D types (8,2^(m−4)) and (4,6,2^(m−5)) have relative weights 8(m−1)_3 2^(−3n+12) and (8/3)(m−1)_4 2^(−3n+12).

In particular, under uniform admissible labeled witness triples,
\[
\Pr(D)\sim(m-1)2^{-n+3}.
\]
This is one exponential tier earlier than the genuine anti-permutation 6-cycle defect, and is an upper bound on the incidence-weighted probability of a physical pair lacking an involutory witness. It is not an asymptotic for uniform distinct marked pairs or for NS classes.

For n=2m+1 the leading C partition (3,2^(m−1)) and leading D partition (1,4,2^(m−2)) have the SAME c=m²−m+1. The bad-orbit factors and centralizers give weight ratio w(D)/w(C)=m−1. Contributions of all other types are exponentially smaller than these leaders; thus
\[
\Pr(D)=\frac{m-1}{m}+o(1/m),\qquad \Pr(C)=\frac1m+o(1/m).
\]
Unlike even n, every physical pair in this witnessed bank lacks an involutory witness.

For completeness, a uniform remainder estimate follows from the even-cycle half-lengths a_i. Write E=Σ a_i, t=# even cycles, d=E−t=Σ(a_i−1). Since gcd(a_i,a_j)≤(a_i+a_j)/2,
\[
c_{\rm even}=E+2\sum_{i<j}\gcd(a_i,a_j)\le E t=E^2-E d.
\]
The total half-length in parts a_i>1 is at most 2d, so the ratio of their permutation multiplicity to the all-two baseline (with the prescribed odd cycles held fixed) is bounded by (2E)^(2d). There are at most 2^d possible patterns of the positive increments, and the bad-orbit factor is ≤n. These factors are dominated by the geometric exponential losses. In F with E=m−1, two fixed points contribute 2t+1, hence loss from λ_0 at least (m+1)d and all nonleading patterns have d≥2. In even D, E=m, d=1 exactly λ_1 and every other pattern has d≥3, giving loss at least 3m from m², enough for o(w(λ_1)). For odd C, E=m−1: the 3-cycle contributes one interior orbit and t+2h cross orbits with even cycles, where h=# a_i divisible by 3≤d/2. Loss from the leader is at least E d, with others d≥2. For odd D, E=m, the fixed point contributes t; any nonleading d≥3 gives c≤(m+1)(m−d), a loss at least m+4 from the odd leader. Combining the multiplicity bounds with these inequalities gives exponentially negligible tails in the odd ratio and products, despite polynomial factors. The n! factors cancel in every relative comparison.

## Connections

The [directed cycle pairing](https://github.com/eliottcassidy2000/math/commit/f29d7762646a196bb1b969ed1a20039971ecebe3) retains the literal antipodal orbit; the [anti-automorphism fixed-arc rare-cycle expansion](https://github.com/eliottcassidy2000/each-problem/commit/2b0a74e213fd8f54b30e14eb348ca43609045155) is the genuine zero-defect comparison; and [endpoint swap case](https://github.com/eliottcassidy2000/math/commit/12de668a39b524d8a2a0d0459e35a5e166f94624) distinguishes a physical fold from an incidence count. The structural transfer is a unique defective orbit plus an odd stabilizer parity, not a reconstruction of the whole folded-face graph. In particular the new parity receipt explains why one must retain the diameter mark instead of only its vertex-permutation sign.
