# Simultaneous short pivot packets over a finite bank of prime fields

This extends the [prime-field source audit](https://github.com/eliottcassidy2000/absolute-shtuka/commit/88d96e73db80d4c4f50f2e7e93db3df9ecc42ca9) for a common fixed homogeneous degree. Let S be a nonempty finite prime set; at each p let V_p ⊂ F_p^s be a prescribed subspace of dimension d_p≥1. Seek a *primitive* integral vector H whose reduction at every p is nonzero and belongs to V_p. Put
```
P = product of p in S,
D = product of p^(s−d_p) in S.
```
There is always such an H with ||H||_∞≤P/2 for P even, or ≤(P−1)/2 for P odd, by CRT. More substantially there are at least
```
product_(p in S) (p^(d_p)−1)
```
distinct residue classes of legal vectors, and one can force uniform nonvanishing in a *small* box if higher-dimensional cosets have enough independent short differences, as follows.

## Linear-independent lattice test

Let L={x∈Z^s : x mod p∈V_p for all p∈S}; it has index D by CRT. If there exist short lattice vectors v₁,…,vₘ, with ||v_i||∞≤B, and for each p at least one v_i is nonzero mod p, a choice of coefficients 0≤c_i≤|S| yields a combination H₀ nonzero at every selected prime **provided every p>|S|**. Indeed over the integer grid {0,…,|S|}^m, each particular prime forbids at most (|S|+1)^(m−1) points: choose a nonzero coefficient direction of the vector map and fix the other coordinates. The union of the forbidden sets is strictly smaller than the grid. Divide H₀ by its content: it is a unit at every prime watched, preserving all certificates. The resulting height is at most m|S|B. One can reduce this to |S|²B by retaining one successful direction per prime. This criterion requires one common short generator bank; it does not infer it from the separate prime-wise shortest vectors. If small primes must be kept, their congruences can first be resolved by CRT; that changes the allowed coefficient box and the argument must be applied to the surviving directions.

## There is an exact fixed-degree obstruction to a prime-uniform height bound

Fix s≥2. Choose any sequence of primes tending to infinity and, for each p, choose a line V_p avoiding the reductions of every nonzero integer vector of height at most H_p, with H_p=o(p^(1−1/s)). Such a choice exists for all sufficiently large p: at most (2H_p+1)^s−1 projective points are forbidden, while there are (p^s−1)/(p−1) lines. Thus even a globally specified family of nonzero pivot spaces can lack any uniform bound, and every single fixed primitive vector can occur at only finitely many primes. This is a dimension-only example, not a claim about the released spaces.

On the other hand a fixed rational subspace, presented by one integer matrix of fixed rank whose reductions describe the relevant conditions outside finitely many primes, has a common primitive vector as soon as the rank is <s. Pick one nonzero maximal-rank minor and solve the dependencies against a single additional column. The cofactor vector is in the integer kernel, remains nonzero at every prime by primitivity, and its infinity height is at most r! times the r-th power of the input entry bound. The important source question is therefore a fixed rational presentation (or a comparably strong uniform spanning condition), not merely a modular pivot rank or modular recovery after the choice.

## Scope

This compares the [actual cap where one quotient recovers the already chosen pivot](https://github.com/eliottcassidy2000/math/blob/db0825b3ee123b233734c3443eed52a6af60bbe4/research/project11_two_quotient_charts_reconstruct_auxiliary_pivot_20261215.md) with the [two-axis denominator audit](https://github.com/eliottcassidy2000/absolute-shtuka/blob/28a3fff0c6f7cbaa7673d02ca2f464cd118c9872/sources/fermat-project11-two-axis-truncated-cofactor-height.md). A certificate space needs to be fixed at its true homogeneous degree and before mapping quotient arms; varying degrees or a prime-dependent field pivot do not meet the fixed-matrix premise. This is a short-vector criterion, not a proof that Project 11 has the required common integral presentation.
