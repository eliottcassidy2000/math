# What residue independence would give for fixed small moduli in Gilbreath

The [triangular endpoint sieve](https://github.com/eliottcassidy2000/math/blob/507438206ddaf09d7b1185dd78540ffa5abcd4d6/research/gilbreath_triangular_endpoint_sieve_excludes_large_modulus_runs.md) treats growing moduli unconditionally but leaves fixed small moduli open. Here is a precise sufficient hypothesis for that gap, and the exact law for several of the runs. The needed independence is on **prime residues after conditioning on the gap shape**. Fair fold signs are neither required nor a substitute.

## A residue model with the sign chamber arbitrary

Start with full prime gaps (row zero); for half-gaps use the convention below. At row d, a run of m cells depends on the m+d+1 original prime positions. Fix the signs of the ordinary real absolute-difference operations, with no restrictions on their distribution. Supply independent prime-coordinate residues uniform on the units mod Q, with Q odd. A cell, in its fixed chamber, is linear in its prime coordinates with rightmost coefficient +1 or −1. Mark the m successive rightmost positions. Conditional on all preceding positions, the residue requested for that cell forces one value of the new position. It may be a nonunit. Consequently, uniformly in the chamber,
```
Pr(any prescribed m-cell word mod Q) ≤ φ(Q)^(-m).
```
For the all-zero word, assigning every prime position the same unit supplies a lower bound φ(Q)^(-(m+d)). Thus at fixed depth the exponential rate in m is exactly log φ(Q), independently of which signs were chosen. The same argument works over any fixed collection of odd prime powers by CRT. For half-gaps, 2 is invertible in these odd rings.

A weaker sufficient hypothesis already gives a long-run bound: conditional on the chamber and on all previous residues, suppose that the largest probability of any value of the next marked prime residue is θ<1. Then any prescribed m-cell word costs at most θ^m. A union bound over the queried rows and start positions costs just their number. This is a *conditional min-entropy bound* on the residues; it is not a hypothesis of fair or independent comparison signs.

For dyadic half-gap reads modulo 2^b, sample prime residues uniform on the odd classes mod 2^(b+1). Write each as 1+2u_i, with u_i uniform on the whole ring mod 2^b. The half-gaps are u_(i+1)−u_i. Now every pivot residue is available, and the m row outputs are **exactly jointly uniform**, for any fixed chamber. In particular, all-zero parity runs and all-one parity runs each cost exactly 2^(-m); for parity alone the signs are erased mod 2 and no conditioning on the chamber is needed.

## One rectangle is not m times D independent tests

Suppose the m cells at the same starting position are required to be zero modulo Q on each of rows d,d+1,…,d+D. This is equivalent to having m+D consecutive zeros in row d at that position. If one row starts with m zeros, each zero on the row below forces its next supporting parent to be zero whenever the previous parent is already zero. Equivalently, work upward from the bottom row and extend the zero interval one column at each step. Signs play no role in this implication. Conversely the initial zero interval makes the entire rectangle zero.

Thus under the dyadic residue law the exact probability is (2^b)^(-(m+D)), not (2^b)^(-m(D+1)). The odd-unit upper and lower bounds above apply with m replaced by m+D. This dependence is consistent with [actual bounded windows of arbitrarily long modular runs](https://github.com/eliottcassidy2000/math/blob/b829f3cc4dde9a97c3b1fa2291396730b43195e1/research/gilbreath_strict_bounded_prime_windows_with_arbitrary_fixed_modular_runs.md): frequency is a separate question from existence.

## When the chamber matters

For the first folded row (d=1), zero modulo an odd prime p means equal consecutive gap residues. The m+2 prime positions must therefore form an arithmetic progression mod p avoiding zero. The common difference 0 gives p−1 choices; each nonzero difference allows max(p−m−2,0) starting residues. Thus under uniform independent unit residues, with **no sign hypothesis**, the first-fold zero-run probability is
```
[1+max(p−m−2,0)] / (p−1)^(m+1).
```
For m≥p−2 the sole progression is constant. This also gives a conditional asymptotic for this event under the fixed-length residue-word equidistribution conjectured by [Lemke Oliver and Soundararajan](https://rlemke01.math.tufts.edu/papers/16-primebias.pdf); it needs no joint law of rescaled gap magnitudes.

At depth two, if ε_i is the first-fold sign, an m-cell zero run forces first-fold residue constant c. Write g_i for full-gap residues. Then g_(i+1)=g_i+ε_i c. The prime residues are a_j=a_0+jg_0+c S_j, where S_j=Σ_(i<j−1)(j−1−i)ε_i. The exact chamber law is
```
(p−1)^(-(m+3)) Σ_(g,c in F_p) [p−#{j g + c S_j : 0≤j≤m+2}].
```
It depends on the signs: at p=3 and m=4 the sign sequence (+,−,−,+,−) allows 2 of the 128 unit tapes; (+,+,+,+,+) allows 8. These are not assertions about actual prime frequencies.

## Transfer limits

A joint prime-centered limit in which scaled gap magnitudes and unit residue words are independent suffices for the fixed-window chamber-dependent formulas. To control long runs on an H(X)-cell window as X grows, fixed-length convergence is not enough; the conditional bound must be quantitative at the run scale, or replaced by a sieve with equivalent multiplicative savings. The [prime-2 wall](https://github.com/eliottcassidy2000/each-problem/blob/main/gilbreath/README.md) uses a single anchored trajectory, not a typical-start model. The calculation is a precise target for evidence about the small moduli; it is not that missing evidence.
