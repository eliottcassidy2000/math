# Nearby Armstrong wheel biases have a smooth, positive joint law

The [joint finite-height records](https://github.com/eliottcassidy2000/math/blob/bc1cf08258eef84c63faf8b44c26dad4270e5aaa/research/riemann-armstrong-joint-third-shift-record-cross-polytope.md) share one prime budget and form a cross-polytope on the extremal scale. In the typical-shift limit the same coordinates instead have an **everywhere positive smooth joint density**. Thus all sign patterns occur on positive limiting proportions, even though the coordinates are not defined from independent shifts.

Fix distinct integers d_1,…,d_k divisible by 6. Draw h uniformly among positive multiples of 6 up to H, ignoring the finitely many initial h with an inadmissible size h+d_i≤2. Put Z_i(h)=log R(h+d_i), where R is the oriented candidate ratio. The joint limit as H→∞ is

    Z = log(4/5)·(1,…,1) + Σ_(p≥5) (g_p(J_p+d_1),…,g_p(J_p+d_k)),

with a **single** J_p uniform mod p at each prime, independent across primes. CRT for bounded primes and the [scalar mean tail bound](https://github.com/eliottcassidy2000/math/blob/568b9cb65602d88d74a83d6aa2a77902ab63487c/research/armstrong-fixed-shift-wheel-random-euler-law.md), summed over the finitely many offsets, prove the joint convergence. The Euler sum is absolutely convergent almost surely.

## Smoothness in every direction from common noncollision residues

For large p≡3 mod 8, remove the O(k) residue classes of J where some J+d_i is a twin collision, a zero shift, or the exceptional carry-row shift. The [two noncollision scores](https://github.com/eliottcassidy2000/math/blob/fb2a2017c592aa042c006663f6e1f6327e79096e/research/armstrong-third-shift-wheel-smooth-positive-density.md) for each coordinate depend only on χ(−J−d_i), and their difference in magnitude is Δ_p=(4+o(1))/p⁴. All 2^k sign patterns of this character vector have probability 2^−k+O_k(p^−1/2) at sufficiently large primes. Indeed expand the product of the k sign indicators; each nonconstant term is a quadratic character sum of a squarefree product of distinct linear factors, so the Weil bound applies with O_k(√p) error. Only finitely many primes make two of the fixed shifts coincide. Removing the named exceptional residues does not change the estimate.

For a Fourier vector ξ choose i with |ξ_i|=||ξ||∞. Two character patterns that differ only at i have the same phase difference |ξ_i|Δ_p whatever the other coordinates of ξ. On primes in [2||ξ||∞^(1/4),3||ξ||∞^(1/4)] of class 3 mod 8, this difference stays bounded away from 0 and 2π. Both patterns have mass bounded away from zero for fixed k. As in the scalar argument, the independent-copy formula for the squared Fourier modulus gives a factor bounded away from 1 at every such prime. The prime number theorem in the fixed progression then yields

    |φ(ξ)| ≤ exp(−c_k ||ξ||∞^(1/4)/log ||ξ||∞)

for all sufficiently large ||ξ||∞. This holds already for the partial Euler sum over primes 3 mod 8 alone. Fourier inversion gives a C∞ density, with every derivative bounded and continuous.

## Full support of an independent remainder

At sufficiently large primes p≡7 mod 8 all residues −d_i±2 are distinct. The offset differences are multiples of six and cannot equal ±4 over the integers, so only finitely many primes can create these coincidences. Prescribing the + or − collision for coordinate i produces a vector ±e_i/p+O_k(p^−2) in sup norm, by the same local collision expansion. A noncollision choice contributes O_k(p^−2) in all coordinates. The sum of 1/p over this prime class diverges. Thus from an arbitrarily large cutoff, one can steer each coordinate of a finite partial sum toward any prescribed target using a finite disjoint set of primes for that coordinate, with arbitrarily small overshoot. The total cross-coordinate error is bounded by O_k(Σ_(p>Y)p^−2), arbitrarily small as the starting cutoff Y grows. Prescribe the intervening primes to have noncollision residues, and then the unprescribed tail is small with positive probability by its L¹ bound. This proves full support for the independent remainder (the other prime classes outside 3 mod 8 may be kept noncollision on the finite prefix as well).

The smooth density of the class-3 sum is positive on a nonempty open ball. Convolving with this independent full-support remainder makes the full joint density positive at every vector. Since each coordinate hyperplane has zero limiting mass, each of the 2^k direction patterns has a positive limiting frequency by weak convergence.

The probabilistic full-support law and deterministic shared-prime record constraint use different scalings and are compatible. Neither says that an actual prime triple realizes a named sign.
