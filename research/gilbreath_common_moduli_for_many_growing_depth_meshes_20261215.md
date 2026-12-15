# One odd prime can protect many growing-depth Gilbreath meshes

The [fixed-modulus slab sieve](https://github.com/eliottcassidy2000/math/blob/09753a2e4fcb9b8dd7fb2e6bef6c7e5442775801/research/weil_gilbreath_prime_windows_joint_coarse_mesh_and_odd_modular_margin_20261215.md) is useful when the odd prime must be chosen first. When the modulus can be chosen after seeing the windows, a deterministic divisor-product bound is stronger. It applies to every separated window individually, to growing depth, and to many windows with the **same** modulus.

## The reversed-order bound

Let A be any set of N nonzero integer targets, with M<|a|≤B for all a in A. Think of the targets as folded half-gaps. A prime q in [Q,2Q] fails the margin test if dist(a,qZ)≤M for some a. Fix an integer u with |u|≤M. No a−u vanishes. Every failing prime divides the nonzero integer
```
J = ∏_(a in A) ∏_(integer |u|≤M) |a−u|.
```
The number of failures is therefore at most N(2 floor(M)+1) log(B+M)/log Q. By the prime number theorem, the fraction in the band is
```
O(N(M+1) log(B+M)/Q).
```
There is no probability model for the residues. Repeated targets are counted only once; integer targets of either sign cause no change. The strict exclusion around zero matters: a target of magnitude at most M fails for every modulus, and cannot be included in J. A collection of windows can use the same J, taking the union of their target sets first.

## Actual consecutive-prime windows, with an explicit common-modulus budget

Use the [growing-depth coarse mesh theorem](https://github.com/eliottcassidy2000/math/blob/ea5d3b9c7d86b37cb1d3c2b12fa1cb766d5f3408/research/gilbreath_true_prime_coarse_mesh_growing_depth_uniform_sieve.md). Put L=log X, ℓ=log L, and fix 0<β<α. For β<1, run its proof at scale 8T, with T=L^β (the constant 8 does not alter the sieve exponent). It gives D=floor(c√ℓ) and H=floor(exp(c√ℓ)) for sufficiently small c, on 1−O(1/ℓ) of starts. Keep the span bound Y=ceil(HLℓ)≤L². The proof excludes the zero-entry slabs: a doubled depth-d entry is a nonzero formal word, since each endpoint carries coefficient ±1, and is among the allowed tests. At the enlarged scale every normalized half-gap entry exceeds 8T. All entries are ≤Y, since nonnegative absolute differences never increase the maximum.

For any one of these windows, use N≤(D+1)H, B=Y and M=4T. On Q=L^α the bad fraction is at most
```
O((D+1)H (T+1) ℓ / L^α) = L^(β−α+o(1)).
```
This holds for **every** window in the separated cohort, not just almost all windows after a Markov loss. It works at every fixed α>β, with no upper restriction α<1 in the deterministic step (for Q>Y+M the test is immediate).

More generally choose any K≤L^(α−β−ε) separated windows, where 0<ε<α−β. They can be named independently of each other, and can overlap. The union contains at most K(D+1)H entries; hence all but an L^(−ε+o(1)) fraction of the primes in the band work simultaneously for the entire collection. Perturbing all original prime positions by T/2^(D+3) changes a folded half-gap by at most T/8, leaving margin >3T, and the coarse mesh remains valid. The same calculation also works for any explicit list of nonzero named differences separated from zero; only N changes. For all pairs within each distance channel, the crude N=O(K(D+1)²H⁴) is still subpower apart from K and leaves the same exponents.

The bound cannot be turned around to say that an adversarial fixed q works on every selected window. Unlike the slab sieve it spends distinct prime divisors across the already selected data. It is also an interior result, not a prime-2 wall estimate.

## Archive translations

- [The dyadic prime-packet reserve](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/dyadic-prime-packet-bulk-and-short-cluster-reserve.md) suggests treating the band as a budget: select the excluded primes by charging the packet **after** the rows become known. Here the ledger is log |J|, not reciprocal mass.
- [The centered packet wheel](https://github.com/eliottcassidy2000/translations/blob/main/gilbreath/centered-spike-to-weighted-wheel-fibers.md) fixes moduli and counts allowable starts. The present bound reverses those indices and takes the union over starts before choosing a modulus.
- [Actual composite completions](https://github.com/eliottcassidy2000/each-problem/blob/main/gilbreath/actual-composite-completions-growing-target-frontier.md) distinguish a finite collection of real prime panels from the infinite wall. This result allows a shared growing modulus for a quantified finite collection but does not make a single fixed panel grow indefinitely.
