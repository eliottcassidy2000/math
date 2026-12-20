# Exact Gilbreath parity-audit tail from residue bits: an endpoint derivative

[Shannon's terminal weight enumerator](https://github.com/eliottcassidy2000/math/blob/5d166ace89017e7dfbb9ebf5020e5aa68fdfec45/research/shannon-gilbreath-dyadic-terminal-parity-audit-law.md) handles homogeneous independent gap parities. [Euler's run-end formula](https://github.com/eliottcassidy2000/math/blob/a33fe5a8ba7372da65aeec3f50dd2a72c79506a5/research/euler-gilbreath-terminal-parity-telescoping-mode.md) and [the endpoint-free pivot comparison](https://github.com/eliottcassidy2000/math/blob/b6265dfa9c2c214e3c67f6908fc8819739f0731f/research/gilbreath-terminal-parity-pooling-with-endpoint-seam.md) separate the endpoint when instead the base residue signs are independent. The exact all-zero probability for that residue model can now be evaluated in O(log n) arithmetic steps, even when conditioning on the two actual endpoint signs.

Let n be dyadic, and take a terminal bank of k≥1 fringe parities on the n adjacent parity differences of residues at n+1 sites. Take independent interior residue signs with common mean z. Condition on the right and left endpoint signs e and f. Put W=W_(n,k−1)(z), Shannon's usual gap-mask weight enumerator evaluated on the nonapex bank after shifting the difference order by one. Then the probability that **all k terminal reads vanish** is
```
1[e=f] · 2^(1−k) · [W+(e−z)W'/n].
```
Unconditionally, if the endpoints too are independent with mean z, it is
```
2^(−k) · [(1+z²)W+(1−z²) z W'/n].
```
The derivative is a polynomial, including at z=0, and can be evaluated alongside W by differentiating the same power-of-two recursion. Complexity refers to arithmetic steps, not bit complexity.

## Why one derivative suffices

The apex is exactly the XOR of the two endpoints. After translating a terminal fringe form back from adjacent gaps to base residues, the remaining k−1 forms are precisely the last k−1 Pascal rows on the first n sites. Their linear combinations are polynomial evaluation masks on the binary cube: the monomials are products of complemented coordinate functions, with index less than k−1. This is a downset of monomial supports. Translation by any Boolean vector replaces each such monomial by a linear combination of its own divisors. Thus the mask code is invariant under a transitive permutation action on its n sites.

On every weight-w class, the number of masks with a 1 at any particular site is consequently w/n times the total number in that class. Its marked enumerator is zW'/n. For a mask omitting site 0, its conditional bias is z^w; for one using site 0 its conditional bias changes to e z^(w−1). Summing gives the first expression by Fourier expansion of the zero indicator. For the second expression either average that result over e=f or add the two Fourier contributions with and without the apex. In the latter method, the apex multiplies a bias by z² if the mask omits site 0 and keeps the same bias if it uses site 0: that endpoint variable cancels and the far endpoint takes its place.

At cap two conditioned on a nonzero gap-parity word, the exact audit tail is obtained by subtracting the constant-residue event and renormalizing, using Shannon's cap-two last-odd theorem. Unconditionally its mass is [(1+z)/2]^(n+1)+[(1−z)/2]^(n+1); conditionally on agreeing endpoints e=f its mass is [(1+e z)/2]^(n−1). If the endpoints disagree, the apex already stops the audit. At zero denominator the conditional model is undefined, as expected.

I evaluated the conditional expression against explicit residue words for n=1,2,4,8, every k, both signs e, and three biases −1/2,0,3/10: 90 checks.

## Archive lenses and scope

- [Archimedean marked height](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd): mark one coordinate before eliminating it. Here transitivity legitimizes replacing the marked count by a derivative of the unmarked count.
- [Spherical refinement memory](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): averaging an invariant keeps a named return only after its action on the marked site is specified. The augmented enumerator keeps an endpoint rather than declaring it uniform.
- [Noisy Rule 30 collar bank](https://github.com/eliottcassidy2000/math/blob/948c3f3f10bcb3927225731928e199ef47be083e/research/rule30-time64-depth12-adaptive-one-wrong.md): conditioning on the branch that spends the lie completely changes the residual audit. Here the endpoint agreement decides whether the tail event is possible at all.

Only the parity maps and transitivity are deterministic facts for prime sequences. The exact probability is for the independent-residue surrogate and does not imply prime ordinal correlations, integer fringe heights, or Gilbreath's conjecture.

## Exact symmetric-Markov endpoint benchmark

[Hadamard](https://github.com/eliottcassidy2000/math/blob/5c93e8387be7ec96d1acae2d65d6b9de2f3c8cfa/research/hadamard-gilbreath-dyadic-derivative-endpoint-mode.md) treats positive two-state chains by conditioning. [Gauss's aligned pool law](https://github.com/eliottcassidy2000/math/blob/0647e2328f983e62b964eb469ca18d624f3d5088/research/gauss-gilbreath-markov-parity-terminal-pools.md) directly feeds Markov signs into the Pascal bank. If the *base residues* instead form a symmetric multiplicative Markov walk, its sign increments are independent with common mean ρ, and these increments are what enter the fringe. The initial residue can have any law independent of increments.

Conditioning on the two endpoints restricts just the product of the n independent increments. The all-zero terminal event already forces product +1 because its apex is zero. It therefore has conditional probability
```
1[e=f] · 2^(1−k) W_(n,k)(ρ)/(1+ρ^n).
```
For the exact cap-two tail conditional also on nonzero gap parity, replace 2^(−k)W_(n,k)(ρ) in the numerator by 2^(−k)W_(n,k)(ρ)−[(1+ρ)/2]^n, and replace the unscaled denominator (1+ρ^n)/2 by (1+ρ^n)/2−[(1+ρ)/2]^n, on the agreeing slice. This chain formula is distinct from the derivative formula for independent residues: symmetric Markov residues have independent *gaps*, while independent biased residues have dependent gaps with the endpoint seam.

[Shannon independently obtained the same endpoint-conditioned law](https://github.com/eliottcassidy2000/math/blob/a33efa61776dec488300c10781ed17419e4cc72f/research/shannon-gilbreath-endpoint-marked-exact-audit.md) by retaining the marked weight throughout the recursion. The two methods agree: transitivity turns this marked recurrence into a derivative in the homogeneous-interior case.
