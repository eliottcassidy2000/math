# Exact nine-phase all-depth lift needs three parity coordinates

In an all-depth vector lift keep the unperturbed ordered tape as the leading coordinate, and track periodic parity marks in F₂^d. Ask that (1+E)^r applied to the mark word be nonzero at every phase for every r≥1. Also require that the parity word has **exact period nine**. Then the least d is **three**, not six (the cost of a single irreducible order-nine phase) and not two (the cost if a hidden period-three clock is allowed).

The upper bound is concrete: keep the two-coordinate length-three clock (0,u,v) from the [original three-phase lift](https://github.com/eliottcassidy2000/math/blob/c1d81c89475921ea6b900be9a93ad4a1066e1aa4/research/gauss-gilbreath-three-phase-universal-lift.md), and add a third coordinate with a single 1 in each nine sites. The first two ensure nonzero folds at all depths, the third makes the parity word's period exactly nine. The general [irreducible phase construction](https://github.com/eliottcassidy2000/math/blob/38c52ffa8dcbe1257882d374e019cdc94c34faa6/research/gilbreath-all-depth-odd-period-minimum-parity-coordinates.md) gives six coordinates, but the exact-period problem allows reducible marks.

## Why an exact nine-clock cannot fit in two bits

Identify the two output bits with F₄. The shift module in characteristic two decomposes by
```
X⁹−1 = (X−1)(X²+X+1)(X⁶+X³+1).
```
The final factor is irreducible because 2 has order six mod 9. The constant factor is killed at the first difference. Let ζ in F₆₄ have order nine, let ω=ζ³, and λ=1+ζ. Write every depth-r and index-i output as
```
L(ζ^i λ^r) + M(ω^i (1+ω)^r),
```
with F₂-linear L:F₆₄→F₄ and M:F₄→F₄. This is just the primary decomposition of the nine-period word followed by the coordinate evaluation functional. Exact period nine is equivalent to L≠0.

The normalization is important. In F₂[ζ]/(ζ⁶+ζ³+1), λ⁶³=1, λ²¹=ω² and λ⁹≠1, so λ has order 63 (check by squaring and reducing). Also ζ²¹=ω. Thus the second argument is precisely x²¹, the norm from F₆₄ to F₄, for x=ζ^i λ^r. Taking i=0, r=1,…,63 already sweeps every nonzero x. The condition becomes:
```
L(x)+M(N(x)) ≠ 0 for every x≠0.
```

View F₆₄ as three-dimensional over F₄. On any F₄-line the norm is constant on the three nonzero elements because a³=1 for a in F₄*. Each of the three possible nonzero norm values labels exactly seven lines. Every F₂-linear L can be written uniquely A+B², with A,B F₄-linear forms (the two summands span disjoint six-bit spaces of maps, together all twelve bits). On a line F₄x, L(ax)=aA(x)+a²B(x). Its F₂-rank is two exactly when just one of A(x),B(x) is nonzero.

- If M has rank zero, L has a nonzero kernel.
- If M has rank one, exactly one norm color (seven lines) has M(N)=0. Every such line must have L-rank two (no nonzero kernel). None of the other fourteen lines can have rank two (else its image contains the required nonzero M(N)). But the rank-two line count for L is **0, 8, or 16**, never seven. Independent A,B give the symmetric difference of two projective planes of kernels, five lines each with one common line; one form zero gives sixteen; two nonzero proportional forms give zero.
- If M has rank two, none of the lines can have L-rank two. Since L≠0, A and B are both nonzero and proportional. Off their common kernel plane, the image of every line is the same two-element subgroup {0,u}, since A(x) ranges over all of F₄ under nonzero scaling. The norm color sent to u occupies seven lines and cannot fit in the kernel plane's five. On a line of that color outside the plane there is a nonzero x with L(x)=u, a contradiction.

Thus every working two-coordinate parity word loses its nine-phase component, even though the integral marks could have kept a period-nine label invisible to the parity comparison.

The [period odd-part dichotomy](https://github.com/eliottcassidy2000/math/blob/4fc9ea9cbb2bf5331aa1db2f567402ab28eb4f50/research/gilbreath-power-of-two-phase-obstruction-and-odd-part-law.md) explains why nine works at finite scalar depth. The [Golay affine centroid](https://github.com/eliottcassidy2000/math/commit/c275ecc75826257b8c213ef6e4a1d746eff3e265) suggests keeping a whole line's marked orbit instead of its projected count, and the [quartic matrix comparison](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) suggests testing the subspace kernel against a *coupled* observation. The distinction here is algebraic: the norm color is forced by the common exponent, not independently chosen. No scalar all-depth or consecutive-prime claim.
