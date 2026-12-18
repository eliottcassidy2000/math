# An orthogonal return model and a finite-edit wall for Henriksson's Selberg factors

Source: [Adam Henriksson, *A counterexample to the generalized Riemann hypothesis for the full Selberg class*](https://hexagonmath.org/pdf/2612.03876v1), especially §§2–5. The paper reports a Lean-checked result pending independent review. This note checks a local representation and a rigidity lemma, not the paper's Fourier construction or its formal artifact. The full Selberg class is not the class of Dirichlet or automorphic L-functions.

## Degree 25 as two return lengths and one marked switch

Let m≥3, −1≤t≤1 and r=(1−t²)^(1/2). On e_0,…,e_(m−1) define
```
U e_0     = t e_0 + r e_1,
U e_(m−1) = r e_0 − t e_1,
U e_i     = e_(i+1)       for 1≤i≤m−2.
```
The two special columns are an orthonormal pair on e_0,e_1, so U is orthogonal. The only directed simple circuits in its marked support are the loop (weight t), the length-(m−1) return (weight −t), and the full cycle (weight r²). The first two circuits are disjoint; the full cycle meets both. Expanding det(I−XU) over disjoint directed cycles gives
`(1−tX)(1+tX^(m−1))−(1−t²)X^m = 1−tX+tX^(m−1)−X^m`.
In particular m=25 is exactly the paper's denominator. This puts all eigenvalues on the circle without an inequality. At t=0 the state graph is one 25-cycle. At t=−1 the graph splits into a negative loop and a positive 24-cycle; there is a repeated −1 eigenvalue. Their traces are explicitly `25·1_(25|k)` and `(−1)^k+24·1_(24|k)`; the latter is a divisor test, not the ordinary aliquot sum. Archive comparison: [March tournament L-function construction](https://github.com/eliottcassidy2000/math/commit/7acb8370c8ce921ee3aed5d35102977a35dcb800) also builds determinants from marked spectral data, but is a formal tournament model. Neither the 25-state carrier nor its functional equation furnishes a tournament encoding of Dirichlet GRH.

The higher local log coefficients are the marked return traces divided by k. In particular for 1≤k≤m−2, `tr(U^k)=t^k`, at k=m−1 it is `t^(m−1)−(m−1)t`, and at k=m it is `t^m+m(1−t²)`. This follows by factoring
`det(I−XU)=(1−tX)(1−X^(m−1)(X−t)/(1−tX))`
and extracting the first two new coefficients of minus the logarithm. The first tap t keeps the local mark; the circle location of the spectrum alone does not.

## No nontrivial finite repair with the same gamma data

Suppose F and G are nonzero normalized Dirichlet series with Euler products convergent on a right half-plane, admitting functional equations with the same gamma factor list (up to reordering), and all local reciprocal roots on the unit circle. Allow different positive conductor parameters and unit root numbers. If their local factors agree outside a finite prime set, then **every local factor agrees and F=G**.

Indeed, the quotient H=F/G is the finite product of local ratios. Every zero or pole of that finite product lies on Re s=0. Dividing the two completed functional equations reflects its divisor across Re s=1/2, since the gamma factors cancel and the conductor/change-of-sign term is nonvanishing. No point on Re s=0 can have a reflected zero or pole on Re s=1, so the quotient divisor is empty. A particular prime p contributes zero/pole sequences with spacing 2π/log p. For distinct primes p,q these spacings have irrational ratio, because a rational ratio would give p^a=q^b. Hence any two such sequences for different primes meet at most once. After cancelling the local numerator and denominator at a fixed prime, any remaining divisor would contribute an infinite sequence that finitely many other prime sequences cannot cancel. Thus all local ratios are constant, and their normalization at X=0 makes the constants one.

Applied to the paper's finite prime packet, this does not certify the infinite repair map. It says why aiming to keep only a finite exact correction while retaining the archimedean comparison and unit-circle local spectra cannot work. The [marked Dirichlet GRH tournament transfer](https://github.com/eliottcassidy2000/math/commit/38b972da379328e29bb66ce2d5d7f569bed1ac18) instead tracks a named prime remainder at all heights; its arithmetic input is not superseded by this finite rigidity result.
