# Erdős #25: virtual periodic envelopes and a dense thin separating board

Sources: [Erdős #25](https://www.erdosproblems.com/25), [variable-depth first-owner guards](https://github.com/eliottcassidy2000/math/commit/c9863b5ea40608c0d3f89114492aa739c1cbeaf5), [laminar screens](https://github.com/eliottcassidy2000/abstract-structures/blob/bd5d2421b52897801d2f6fff4a5830dca497b81c/abstract-concepts/erdos25-laminar-screens-without-body-or-sparse-moduli.md), [relative-period residual](https://github.com/eliottcassidy2000/math/blob/616e9d7d0efeedd223ca5ada956fb0d07d798598/research/erdos25_startup_residual_is_canonical_modulo_density_zero_20261213.md). This is a sufficient criterion with a separation from covering the original rules by laminar screens, not a solution of unrestricted #25.

Let C_i be the class a_i mod m_i in the profinite integers, U their unactivated union, and H the actual active-hit set in the positive integers, with arbitrary finite delays T_i≥m_i. Haar measure is μ. Introduce virtual cylinders B_j of periods r_j, not necessarily any of the physical moduli. Fix C>0 and assume the reciprocal periods of the virtual cylinders are summable. The rule is entirely numerical: a hit n may be witnessed by B_j containing it if r_j≤Cn. Permit the set E of hit times not so witnessed. Then
```
μ(U) ≤ lower natural density of H;
upper natural density of H ≤ μ(⋃ B_j) + upper natural density of E.
```
The same upper implication holds with logarithmic rather than natural densities of both H and E.

**Proof.** The lower bound uses any finite original union after its finitely many delays. The U measure is the limit of the finite Haar unions. For the upper bound, finitely many virtual classes produce at most their full periodic union through X. For one tail cylinder, the marked hits through X are empty unless r_j≤CX, and are always at most X/r_j+1. The normalized bound is thus (1+C)/r_j. Summability makes the tail contribution uniformly small, so the bound follows on taking arbitrarily long finite virtual prefixes. For the logarithmic version, the marked virtual union itself has natural density μ(⋃ B_j): each fixed cylinder ultimately counts as its full progression, and the same finite-first/tail argument applies. Partial summation therefore gives the logarithmic density of that union; add the exceptional upper logarithmic density of E. The argument applies after any fixed periodic intersection, but needs no independence between virtual cylinders.

**Consequence.** If for every ε>0 a summable bank meets μ(⋃B_j)≤μ(U)+ε and misses hit times of upper logarithmic (respectively natural) density ≤ε, both the hit and survivor sets have the claimed Haar logarithmic (respectively natural) densities. In particular, assign every original class to a containing virtual cylinder and demand almost-everywhere saturation μ(B_j∖U)=0 and summability. Such containment ensures r_j divides m_i and hence r_j≤n on actual hits, so E is empty. This is a cover of *points at allowed scales*, not a requirement to retain each original label on a laminar screen.

## A dense thin board: no finite periodic envelope and no mass-priced laminar cover of the original rules

For each η∈(0,1), construct pairwise disjoint virtual cylinders B_j with periods r_j=k_j! for strictly increasing k_j≥2, dense union V, and sum 1/r_j<η. Enumerate every basic nonempty congruence cylinder. If the next one already meets a chosen root, proceed; otherwise select a factorial-period subcylinder inside it, using a large enough k_j and budget η·2^(−j−1). Every basic cylinder meets V. The virtual union is open and dense, with 0<μ(V)<η.

For each j and each prime p>k_j+1, add the **physical** rule
```
n ∈ B_j,     n ≡ 0 (mod p),      physical modulus r_j p.
```
The two requirements give one class since p∤r_j. The physical moduli are distinct: if i<j and r_i p=r_j q with q>k_j, then q does not divide r_i, hence q=p, contradicting r_i≠r_j. Also the virtual periods themselves are not any physical modulus (a factorial ratio that is prime requires just one new factorial factor, which was excluded by p>k_j+1). Sort the physical moduli increasingly and allow arbitrary finite delays. For a finite list of the large primes in one root, the missed fraction inside the root is exactly the product of (1−1/p), by CRT. That product tends to zero because the sum of reciprocals of the primes diverges. Thus U saturates each B_j in Haar measure, and by the envelope bound the actual activated hit density is μ(V), even for arbitrary delays.

There are two strict separations:

1. **No finite periodic exact envelope sees that mass.** Any proper periodic set misses some nonempty basic cylinder. That cylinder meets some B_j in a nonempty open set, and must meet U in positive Haar measure since U saturates B_j. Some original rule therefore contributes a whole subprogression of arbitrarily late active hits outside the proposed periodic envelope. Every finite periodic exact cover of all actual hits is consequently the whole set, of mass 1.
2. **Every rule-covering mass-priced laminar bank fails.** Already in a single fixed B_j, all the physical rules are pairwise compatible (require zero modulo both primes) and incomparable (distinct prime factors outside r_j). Each laminar screen takes at most one of them. If weighted screens give each of these rules incident covering weight at least one, their Haar-priced mass must be at least sum_p 1/(r_j p)=∞. This contrasts the virtual covering criterion with laminar screens of the actual rule family; it does not contradict allowing other screen types or replacing the names with containing virtual cylinders.

The key information is the economically small **containing** radius r_j, while each physical arrival retains its larger threshold m_i. This makes the example thin in Haar mass but dense in residue support. No assertion is made that arbitrary prescribed rows admit such envelopes, or even approximate ones at scale r_j≤Cn.
