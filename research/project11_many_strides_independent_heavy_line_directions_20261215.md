# Joint heavy-line criterion for many Frobenius strides

This extends the [two-stride exact compatibility](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d0b26a9a404605126f7078977a4fc63e63eac745/sources/fermat-project11-two-stride-heavy-line-joint-census.md) using the [one-stride heavy-line criterion](https://github.com/eliottcassidy2000/math/blob/635c2136ac695a03946d71690f463a5c416d8292/research/project11-two-copy-stride-heavy-line-census.md). It concerns model coefficient spans of a chosen fixed-prime witness, not the Lean selector.

Let L=F_(p^e), let E_i=F_(p^g_i)⊂L be the fixed fields of m≥2 strides, and ask for m **linearly independent** prime-field directions from their respective two-copy banks, on the same rank-r≥3 coefficient space W (where m≤r). Put g_* = gcd_i(g_i), and g_{-i}=gcd of all g_j except g_i.

**Exact criterion.** Such a W exists iff r−m≤g_* and g_{-i}>g_* for all i.

First, the heavy-line criterion says that a contributing stride gives an E_i-scalar line whose intersection with W is exactly an F_p-hyperplane H_i, and its descended direction is the annihilator of H_i. In rank r≥3 every pair of hyperplanes intersects nontrivially, so every pair of its scalar lines has a point in common. After removing zero these scalar lines are cosets of multiplicative subgroups of L*. The group L* is cyclic; in exponent coordinates the cosets are congruences and pairwise compatibility implies joint compatibility by generalized CRT. Thus after one common rescaling all scalar lines become their respective E_i. This handles r=m as well, when the hyperplanes need not intersect in W.

If the m normal functionals are independent, their common kernel has dimension r−m and lies inside E_*=∩E_i. For each i take a vector in the kernel of every other normal but outside H_i. This is an element of E_{-i}=∩_{j≠i}E_j outside E_i, possible only if g_{-i}>g_*.

Conversely choose an (r−m)-dimensional F_p-space U inside E_*, and for each i select u_i in E_{-i} outside E_i. Set W=U+Σ F_p u_i. The sum is direct: in a dependence, reduction modulo the additive subspace E_i leaves only the term in u_i. It likewise shows W∩E_i=U+Σ_{j≠i} F_p u_j. These m hyperplanes have independent normals; the one-stride theorem supplies exactly the required independent directions.

An equivalent test for the field degrees: each i must be the unique minimum for the valuation at some prime factor of e. One prime cannot serve two different i, so m≤ω(e), the number of distinct prime factors. This bound is realizable for the degrees g_i=e/q_i with different primes q_i|e, provided r−m≤g_*. In degree 30 the three fixed fields of degrees 6, 10, 15 have shared degree one and omission degrees 5, 3, 2. They simultaneously give three independent directions at rank 3 or 4, but not at rank 5. Every actual witness still needs the actual hyperplane reads; the degree test characterizes model existence only.

The multiplicative CRT step synchronizes field-line addresses, not the arithmetic choice of the Project 11 coefficient packet across primes. This is also stronger than checking all pairs: e.g. in extension degree 6 the three proper fixed degrees 1,2,3 cannot provide three independent directions even though different pairs may distinguish different data. No claim here about arbitrary dependent triples of directions or general multiple-copy banks.
