# The two signed shortcut tables have a rigid conjugacy, except for 3-adic layer rotations

This uses the [centered signed Collatz tables](https://github.com/eliottcassidy2000/math/blob/c0c3467067b7ac167516b41a3202939aef2f07b3/05-knowledge/results/collatz_a002061_covariance_20261204/README.md) and the [colored prime/composite source neighborhoods](https://github.com/eliottcassidy2000/math/blob/c0c3467067b7ac167516b41a3202939aef2f07b3/05-knowledge/results/centered_collatz_prime_lines_20261203/README.md). It concerns **both labeled branches** on the indicated odd residue rings, not cycles of the integer Collatz map with parity guards.

For odd M≥3 let H(x)=x/2 and O_ε(x)=(3x+ε)/2 over Z/M. A signed conjugacy is a permutation J with JH=HJ and J O_+=O_- J, with no affine or odd-function requirement imposed. Negation x↦−x is always one. The following classification asks what arbitrary permutations could also work.

- If 3 does not divide M, negation is the **only** signed conjugacy, for both primes and composites.
- If M=3, it is still unique. For M=3^a, a≥2, there are exactly **2·3^(a−2)** signed conjugacies. Every one is an odd function. Relative to negation, there is a three-choice rotation on each layer of valuations v=1,…,a−2, independently, and a two-choice rotation on the layer v=a−1. The unit layer and zero have no freedom. No classification for mixed products 3^a b with b>1 is asserted here.

## Proof: a unit translation or an invisible top digit

Compose with negation to reduce to permutations C commuting with H and O_+. The unique fixed point of H is zero, so C(0)=0. If (3,M)=1, both branches are invertible and O_+H and HO_+ have the same linear part 3/4 but offsets 1/2 and 1/4. Their quotient is the translation by 1/4. Since C commutes with it and fixes zero, all residues are fixed. This is stronger than verifying the conjugacy within affine maps.

For the ring Z/3^a, C fixes O_+(0)=1/2. The H-orbit of 1/2 is the entire unit layer: 2 has order 2·3^(a−1), since 4 is 1 mod 3 but not mod 9 and cubing a unit that is 1 mod 3 increases the 3-adic valuation of its difference from 1 by one. Thus every unit is fixed. O_+(x) is always a unit, so commutation with O_+ is equivalent to C(x)≡x mod 3^(a−1). For v<a−1 this preserves the valuation layer. The residual fiber can permute the two nonzero multiples of 3^(a−1), but not zero. When a=1 all nonzero residues were already fixed.

Each nonzero valuation layer is a single H-cycle, of length 2·3^(a−v−1). A permutation of that cycle commuting with H is a rotation. For v≤a−2, preserving residues modulo 3^(a−1) permits exactly the three rotations that are multiples of the reduced cycle length 2·3^(a−v−2). At v=a−1 the two positions have the same reduced residue and either rotation is allowed. Any such independent choices commute with H and O_+ by construction. Negation is the halfway shift on each layer, so the rotations are odd and the signed conjugacies are odd as well. For example the composite table mod 25 is rigid, while mod 27 has six signed conjugacies. Divisibility by 3, not primality alone, explains the extra choices.

## Why this does not transfer a gap bound

The two branch arrows here are exact modular maps, but whether an integer can take one is a separate dyadic parity read. Likewise the [prime-gap edge panel](https://github.com/eliottcassidy2000/math/blob/1d5492655c22dcc9ca3bd39cae3d20816204a978/research/gilbreath_growing_depth_sign_independent_prime_panels_20261214.md) keeps a marked edge and its sign orbit through all folds. The 3-power layer rotations identify the digits a noninvertible map forgets; they do not turn ordinary Cramér-scale gap control into a statement about a particular residue pattern, or settle convergence on either integer sheet.
