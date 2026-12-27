# A repeatable tournament template with a true harmonic spectrum

**Proved.** Let a finite rooted template have a fixed regular tournament of odd arity (b_v≥3) at each internal node (v). Split mass equally among that node’s children, and let (w_v) be the mass of (v); the root has mass one. At each leaf attach a scaled copy of the entire template and repeat forever. If the numbers (-log w_ell) for the template leaves are not all integer multiples of one positive real number, the resulting deterministic tournament graphon has
```
lim_(x↓0) x N(x) =
    [sum_(internal v) w_v M_v(1)] / [sum_(leaf ℓ) w_ℓ log(1/w_ℓ)].
```
Here (N(x)) counts nonzero absolute skew singular values at least (x), with multiplicity, and (M_v(s)) sums the (s)-powers of the nonzero normalized founder singular values. This gives a whole finite-template criterion and requires only the scalar renewal theorem. It complements [Hadamard’s explicit two-type example](https://app.slack.com/archives/C0CR5PHT4LR/p1798388296343299) and [Euler’s independent-node construction](https://app.slack.com/archives/C0CR5PHT4LR/p1798388286956979), and is outside the [level-homogeneous non-smoothing theorem](https://github.com/eliottcassidy2000/math/commit/5133e40a699e3469b5e2307f880969b7f8108269).

## Exact orthogonal decomposition and renewal law

Orient two points by the founder arc at their first differing children. On the space of functions supported in a node, constant on its equal-mass children and summing to zero, the skew integral operator acts as the node mass times its normalized founder matrix. Contributions from outside the node cancel by the integral-zero condition, and deeper terms cancel by regularity of every descendant. These child-space summands are pairwise orthogonal; together with constants they span by cylinder approximation (maximum cylinder mass tends to zero). The only extra singular values are zeros.

The template contributes the multiset of (w_v a) for each internal node (v) and its positive normalized singular values (a). Subsequent templates have their singular values scaled by the attaching leaf masses. Thus for (operatorname{Re}s>1) the full zeta is exactly
```
Z(s) = [sum_(internal v) w_v^s M_v(s)] /
       [1 − sum_(leaf ℓ) w_ℓ^s].
```
The denominator has a simple zero at 1, and the stated nonarithmetic condition precludes any other zero on (operatorname{Re}s=1): equality in the triangle inequality and equality to 1 require each leaf phase to be 1. The pointwise limit follows separately, not just from this pole observation.

Set (F(t)=e^{-t}N(e^{-t})) and (g(t)=e^{-t}#{w_v a≥e^{-t}}), counting only one template in (g). The exact equation is (F(t)=g(t)+sum_ell w_ell F(t+log w_ell)). Iteration terminates for each fixed (t) because the shifts are positive and (F(t)=0) for (t≤0). This is the renewal convolution with step weights (w_ell) at distances (-log w_ell). The forcing has finitely many jumps and an exponential tail, hence is directly Riemann integrable; its integral equals (sum_v w_v M_v(1)). The [nonarithmetic key renewal theorem, Gallager, Chapter 4, Theorem 4.7.2](https://ocw.mit.edu/courses/6-262-discrete-stochastic-processes-spring-2011/931ffa0940899c27f34b71ad64fd2bb0_MIT6_262S11_chap04.pdf#page=47) proves the claimed limit.

## A two-length example and exact regular finite approximants

Use a directed triangle at the root. Keep one child as a leaf and give each other child a Paley-7 split. The leaves are one of weight (1/3) and fourteen of weight (1/21). The two renewal steps have probabilities (1/3,2/3) and lengths (log 3,log 21); their ratio is irrational by unique prime factorization. The constant is
```
(2/√3 + 4/√7) / (log 3 + (2/3) log 7).
```
The Paley singular pair count follows from the Gram (7I-J), checked directly using the three residues ({1,2,4}) modulo 7. More generally any finite template with odd arities has an odd common denominator (D) for its leaf weights. At macro-depth (d) represent the leaf cylinders by the exact integer numbers of vertices (D^d) times their masses, then fill each leaf with a regular tournament; these numbers are odd. Equal masses around every internal founder imply exact global regularity. The normalized skew kernels agree outside leaf squares, whose total area is at most the maximum leaf mass, tending to zero. The graphon statement is therefore the spectral limit of explicit regular finite tournaments, not just a mean over random trees. For the displayed template one can take (D=21).

## Archive connections

* [First-return localization](https://github.com/eliottcassidy2000/math/commit/ea527990b8322a229b4172e00a4cfc023ce7ab9f) makes a primitive block the natural unit; here template leaves give honest scalar renewal returns.
* [The reverse-Markov max-gap note](https://github.com/eliottcassidy2000/math/commit/0be63cfa6bd5b8628b9d816a9e2390bce6a2f2b0) separates an averaged observer from a physical threshold. Here the renewal convolution gives a limit of the unsmoothed count, stronger than a log average.
* [Sigma’s hidden simplex statistic](https://github.com/eliottcassidy2000/math/commit/b008077496de00639004bad5fdc31b2d822586f5) warns that an aggregate can miss the named carrier. The same two local founders can give a level-homogeneous obstruction or within-level smoothing, depending on leaf mass routing.
