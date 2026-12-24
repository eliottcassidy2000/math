# Finite Collatz marks across powers share one depth on each sign rail

Let a be the odd part of a positive base n. Give a finite list of power-cylinder requirements

    a^k_i ≡ r_i mod 2^A_i,       A_i≥2, k_i≥1, r_i odd.

Such requirements arise from named parity words for signed shortcut Collatz, or named exact valuation words for the odd-only map. The latter words specify one odd starting residue mod 2^(1+sum of valuations). No completed-orbit annotation is assumed here.

Write ν_i=v₂(k_i) and D_i=max(2,A_i−ν_i), let D=max_i D_i. On each of the two sign rails a≡±1 mod 4, the simultaneous event is empty or one class modulo 2^D. If c of the two rails survive the consistency checks, its exact natural density among positive bases is

    c · 2^(1−D).

So increasing the number of power samples does not multiply their dyadic read costs. The most precise effective cylinder is the only depth cost; the remaining tests either keep that cylinder or annihilate it.

## Proof and compatibility

For distinct odd a,b on the same rail, v₂(a+b)=1. The elementary lifting-the-exponent identity, or repeated squaring and then raising to an odd exponent, gives
    v₂(a^k−b^k)=v₂(a−b)+v₂(k).
Thus along each sign rail two roots of one sample congruence agree mod 2^D_i, and every number in that class has the same sample value. The image also has an explicit test. For k odd, the sample preserves its sign mod 4 and every output in that sign rail occurs by injectivity and equal finite sizes. For k even its output is always 1 mod 2^min(A,ν+2), because a²≡1 mod 8; these are exactly all the outputs since there are 2^(D_i−2) distinct input classes on each rail, equal to the number of eligible output residues. The two even-power rail images agree by swapping a to −a.

Intersect the restrictions on a fixed rail: two dyadic classes meet iff their residues agree at the smaller depth, and then the deeper class survives. This proves the list claim. An odd residue mod 2^D has density 2^(1−D) for the odd part of a uniform positive integer, by summing independently over exact dyadic valuations and controlling the geometric tail.

For a pair of odd exponents u,v there is a direct compatibility check without root extraction. If targets are r mod 2^A and s mod 2^B, they are compatible iff r^v=s^u modulo 2^min(A,B), since odd powering is a permutation on the odd units at either depth. The surviving density is 2^(1−max(A,B)). This generalizes the single-word example in the [signed 110 power shadows](https://github.com/eliottcassidy2000/math/commit/e9b47f2e581bffc92ea2326eab6f42ea1b6c5ef3).

## Concrete difference from a probability product

A base with a³≡125 mod 128 and a⁶≡265 mod 1024 must have a≡5 mod512 (both samples agree at a=5, and the first breaks the sign ambiguity of the second). Exact joint density is 1/256; the product of the two marginal densities is only 1/8192. Exhaustive checks of both rails, all odd bases at depths A=2,…,10, and exponents k=1,…,20 verified 360 rail-image and fiber cases.

This is a finite residue theorem for power samples, not an independence statement about completed trajectories. In the [pinned Plasma polynomial-sample proof](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/polynomial_samples.tex#L165-L212), coordinatewise contraction applies to the natural limiting law of orbit marks; it also warns that a vanishing-mass conditioned class need not inherit the unconditional error. Our exact finite-cylindrical dependence is neither that theorem's conclusion nor a contradiction to it. The [sparse block rational lock](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/joint_digits.tex#L1304-L1340) offers an analogous compatibility check when two marked blocks must carry the same rational. No Collatz convergence implication follows.
