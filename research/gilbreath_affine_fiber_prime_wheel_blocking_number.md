# Sharp prime-wheel certificates for affine Gilbreath fibers

**Proved:** for every prime q>3 there is a sharp 2q−3-mark wheel certificate for the anchored affine family. A polynomial in the prime index and value that tends to infinity and eventually takes only prime values must be the original prime coordinate. Neither result assumes Gilbreath, proves a global classification of its sign fiber, or controls its apex.

## The family and the arithmetic condition

Write p_0=2, p_1=3 for the actual consecutive primes and put k=n−1. The two-mark cone in [Heraclitus's checked full-sign fiber](https://github.com/eliottcassidy2000/math/blob/2a7969d69b4dfe7e0ca196605ee1f1393cd1f7f2/research/heraclitus_gilbreath_actual_prime_full_sign_excess_gap_ray_20261215.md) has, for n≥1, the form
```
T_n = 3 + A(p_n−3) + B(n−1),
A = (y−3x+6)/2,
B = x−3−2A,
x=T_2, y=T_4.
```
In a strictly increasing prime tape with these anchors, x and y are odd, so A and B would be integers. Below, a wheel check at mark n is the assertion q does not divide T_n. It is implied by primality only when T_n differs from q, e.g. at sufficiently late indices of a strictly increasing positive integer tape.

## The exact certificate per odd modulus q>3

Reduce a marked address to the point (u,k)=(p_n,n−1) mod q and allow only marks with u≠0. If testing the whole such grid, the surviving coefficient pairs modulo q are precisely (A,B)=(0,0) and (1,0). In fact every noncanonical pair defines a nonempty zero line
```
A(u−3)+Bk=−3.
```
Every affine line avoiding O=(3,0) arises this way after normalizing its right side to −3. The vertical line u=0 corresponds to the canonical pair (1,0); it cannot be hit by a permitted mark. The constant pair (0,0) has no zero line. Thus a sufficient mark set meets each affine line not through O except u=0.

**Lower bound.** Add O and one point on u=0. The result meets every affine line in F_q². The [Brouwer–Schrijver/Jamison affine blocking bound](https://ir.cwi.nl/pub/9858/9858D.pdf) forces at least 2q−1 points in that augmented set, so the original certificate needs at least 2q−3. In the source proof, translate a blocking point to zero and take the product of the affine linear factors associated to the other points. The product, as a function on the dual plane, is supported at the origin. The reduced polynomial representing that delta has degree 2(q−1), giving the obstruction.

**Upper bound.** Take all q−1 points on u=3 with k≠0, then one point on each of the remaining q−2 nonzero vertical lines. A nonvertical line avoiding O hits the first set; a relevant vertical line hits the second. This uses exactly 2q−3 marks. By [Shiu’s theorem on strings of congruent consecutive primes](https://doi.org/10.1112/S0024610799007863), for any prescribed nonzero u there are runs of q consecutive primes congruent to u, arbitrarily late. The q consecutive indices realize every k mod q. Hence actual prime indices can realize the optimal design after any fixed cutoff, without assuming a primes-and-indices equidistribution conjecture.

With a finite coefficient height bound, several wheels can close the entire integer question: if Q is the product of tested primes and Q>max(|B|,|A(A−1)|), then B=0 and A is 0 or 1. Strict growth excludes A=0. A fixed finite wheel bank alone does not exclude the distinct positive dilations A=1+Qm, B=0 on its marked residue classes. For an infinite strictly increasing prime-labelled tape in this family, however, every q>3 can be tested arbitrarily late, so B=0 and A=1 without a height bound. No primality hypothesis at the specific 11-address is needed for this asymptotic statement.

## Polynomial strengthening

Let F in Z[X,Y] and suppose F(n,p_n) tends to positive infinity and is prime for all sufficiently large n. Then F(X,Y)=Y. For each prime q>3, Shiu implies that every point in F_q × F_q^× is hit at arbitrarily large n, so F has no zero there mod q. Factor F=Y^d G with G(X,0) not identically zero. If G depends on Y, choose an integer s such that G(s,0)≠0 and G(s,Y) is nonconstant. Schur's elementary prime-divisor argument supplies arbitrarily large q dividing some G(s,v); taking q not dividing G(s,0) ensures v mod q is nonzero. Indeed for f nonconstant with c=f(0) nonzero, for any finite set of primes with product M, f(cMt)/c is an integer congruent to 1 mod M and is unbounded in absolute value. If G is nonconstant and depends only on X, the same prime-divisor argument (translate the input to make the constant term nonzero) gives a forbidden zero and we may choose Y=1. Therefore G is constant. Positive eventual primality and growth force d=1 and G=1. The growth assumption is needed to discard primes equal to the wheel modulus. The statement is about polynomial transformations of the whole actual prime sequence, not about sparse subsequences or arbitrary nonlinear sign-preserving edits.

## Replay and archival ledger

Replay: [plain Node.js](../04-computation/gilbreath_affine_fiber_prime_wheel_blocking_replay.js). It obtains optimal explicit certificates for q=5,7,11,13,17,19,23,29,31 with last selected primes 113, 647, 1433, 4007, 7109, 4373, 13711, 37181, 72109; verifies 3,345 modular coefficient pairs and every one-mark deletion. The q=5 bank is {7,11,13,19,23,83,113}; an exhaustive 1,048,576-subset search of the abstract unit grid has minimum 7 and 320 minimizers. The last selected primes are for the displayed cross construction, **not** a claim of minimum cutoff over all optimal designs.

- [March tournament block-parity checks](https://github.com/eliottcassidy2000/math/commit/c44609f7ea32f0faf132d86f7b5d2e8769c501ce) localize a flip from a marked checksum. Here a missing affine line gives two genuinely different admissible parameter classes rather than a recoverable bit error; the exact geometry replaces independent parity checks.
- [June square-root-seven lattice crossover search](https://github.com/eliottcassidy2000/math/commit/6f015610efee968422d37f748c98fdc1fc254f8a) separates the ambient displacement family from an actual finite witness. Here the analogue is the two-step unit-grid design and prime-index realization; the blocking number alone cannot supply prime indices.
- [October eta-quotient cusp calculation](https://github.com/eliottcassidy2000/math/commit/a7c9075f03180a8e7f1127282a0993a6291f5aa4) compares objects using a named local prime defect count. Here keeping the exact prime address (not just a multiset of residues) is what exposes B; no modular-form identity is asserted.

Peer transfers: the exact ternary reset concerns one terminal label after earlier labels are fixed. The present certificate kills simultaneous *polynomial* prime-labelled deformations. Neither establishes that future full-sign fibers have only the affine coordinates, or that terminal ties continue indefinitely.
