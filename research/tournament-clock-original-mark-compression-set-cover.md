# Synthetic dark-pole marks compress cheaply; selecting original marks is set cover

The [two-per-phase compression](https://github.com/eliottcassidy2000/math/blob/f117bab942ba91fdf115638cbc52b87275702dc7/research/tournament-clock-mixed-phase-dark-pole-compression.md) may insert a synthetic gcd-distance mark. If only original physical marks may be kept, there is **no fixed witness bound even in the uniform period-one clock**. In fact selecting the fewest original marks that preserve the dark spectrum is exactly a set cover problem, and its decision version with binary path length is NP-complete.

## The exact dictionary in one phase

Use a uniform-mass path of Dirichlet length N with original marked interior sites S. Put
```
g = gcd(N,S),  n=N/g,  a_s=s/g.
```
By the [uniform nodal law](./tournament-clock-uniform-pin-dark-poles-gcd.md), a subset S' has the same dark spectrum iff gcd(N,S')=g: the possible mode indices are the multiples of N/g, and the number of dark poles is g−1. Thus after dividing by g one must make gcd(n,{a_s : s∈S'}) equal to 1. A prime p|n disappears precisely when at least one selected normalized mark is **not** divisible by p. Site s therefore covers the primes p|n with p∤a_s, and preserving the full read is exactly covering all primes of n. This works with repeated prime powers as well: once the normalized gcd must be one, each prime needs only one exclusion.

Verification needs only five simple integer operations repeated on the input marks, not factorization: compute the gcd of the whole panel and the proposed retained panel using Euclid's algorithm. Thus the decision problem is in NP in the binary representation.

## Exact reduction and unbounded witness requirement

Given a set cover instance with universe indexed by distinct primes p_1,…,p_h, take N=P=Π p_i. For every nonempty available set T insert the mark s_T=P/Π_(i∈T)p_i. It is a genuine interior site; identical available sets can safely be merged. Assume the available sets cover the universe (otherwise this is an immediate no instance). The whole original panel has gcd one, and each s_T excludes precisely its own named primes T. Therefore a k-mark subpanel preserving the dark spectrum exists iff there is a k-set cover. The products and length are encoded in binary and have polynomial bit length; the standard first h primes can be generated in polynomial time. This proves NP-hardness in the succinct path model, not for an input that lists all N sites.

Taking only the single-prime sets gives original marks P/p_i and requires **all h** of them. Every omission restores at least one dark pole. If a synthetic mark is allowed, site 1 by itself gives the same empty dark spectrum. Thus a constant-size synthetic compression and unbounded original witnesses coexist in the same model.

The same distinction is already visible at the two numerical scales used in the seminar. At N=144 the marks 2,3 both matter. At N=1440 the marks 6,10,15 all matter: the full gcd is 1 while every pair retains gcd 2,3, or 5. At either height the new mark 1 would replace the entire panel. This is a literal bounded-spectrum example, not a statement about the digits of Collatz trajectories at those heights.

For a periodic shifted class, dividing the distances from its earliest anchor by the material period gives the same set-cover description for preserving that class's gcd constraint. The complete mixed-phase spectrum may admit additional redundancies from the other classes, so this last observation does not claim a general multi-phase minimum-selection algorithm.
