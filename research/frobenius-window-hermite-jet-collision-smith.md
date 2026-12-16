# One Frobenius window with jets: unit gluing until two marks collide

## Exact finite-field reconstruction

This is an algebraic model for the proposed frequency-window interpretation, not a derivation of the continuous spectral framework. In F_q[X] put P=X^q−X. The full marked order-r read of an auxiliary polynomial f is the family (f(a+ε) mod ε^r) indexed by a∈F_q. It has kernel (P^r), since the ideals (X−a)^r are comaximal. Exactly rq scalar coefficients suffice, and rq are necessary for a linear read of every degree-<rq polynomial (or even any injective read using scalars of F_q, by counting).

There is a useful *same-parameter* chart, rather than q unrelated Taylor parameters. In F_q[t]/(t^r), take w(t)=−Σ_{q^j<r} t^(q^j). Then w^q−w=t, and P(a+w)=t. Division by the monic P gives the unique box
```
f ≡ Σ_{0≤i<r} P^i f_i(X) mod P^r,   deg f_i<q.
```
At stage i subtract the contributions of the lower f_j already decoded. The t^i coefficient remaining at each a is exactly f_i(a). Interpolate the degree-<q polynomial f_i; iterate. All identical lane labels a are retained across layers. Neither ordinary derivatives divided by factorials nor logarithmic periodicity is required. At r=2, the t coefficient is f_1(a)−f_0'(a). For independent variables with these same field marks, the reconstruction tensors in the separate variables; the exponents of P in those variables keep the separate jet depths. This is a one-variable and separate-variable specialization of the [Project 11 monic box mechanism](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/main/RationalAbc/Elimination/BoxRemainder.lean), not the [Witt weight and length-witness argument](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/main/Edition/P/ExplicitBounds/N/NullVanishingFromLengthWitnesses.lean).

## Integral comparison of two colliding marked jets

Over Z_p, let the two marks be 0,d with d≠0, k=v_p(d)>0; take multiplicities r≥s≥1. Compare the monic box of degree <r+s with the two Taylor reads, taken in Hasse coordinates of lengths r and s. This is an injection between free lattices of the same rank, but need not be surjective. In addition to r unit elementary divisors, if p≥r+s, its Smith exponents are exactly
```
(r−s+1)k, (r−s+3)k, …, (r+s−1)k.
```
In particular two value-and-first-derivative packets at distance p^k have nonunit factors p^k,p^(3k) for every odd p. You lose 3k digits in the worst direction, not k or the total cost 4k. At p=2 the same packet has nonunit exponents k+1,3k−1, including (2,2) at the shallowest collision k=1.

**Proof.** The first r Taylor coordinates at 0 are the first r monomial coefficients. Use them to clear those columns from the other read. The residual square matrix has rows j=0,…,s−1 and columns i=0,…,s−1:
```
H[j,i]=binom(r+i,j) d^(r+i−j).
```
In a t×t minor every determinant term carries the same power d^E, where E is the sum of the column indices r+i minus the sum of the row indices j. The unique row-and-column choice minimizing E takes i=0,…,t−1 and j=s−t,…,s−1, giving E=t(r−s+t). Its constant determinant, denoted C_t, is nonzero: factor the falling factorial (r+i)_(s−t) from column i and 1/j! from row j. The remaining consecutive monic degrees 0,…,t−1 form a Vandermonde at the consecutive points r+i−(s−t), with determinant up to sign ∏_{i=1}^{t−1}i!. All numerator and denominator factors are p-units if p≥r+s. Thus the tth determinantal divisor has valuation E k, and successive differences give the displayed exponents.

For arbitrary p there is an exact stable-depth correction: put δ_t=v_p(C_t) and δ_0=0. If k≥max_t δ_t, then the tth determinantal valuation is t(r−s+t)k+δ_t, since all competing minors have at least one further power of d and integral coefficients. Successive differences again give the Smith slots. The full determinant is d^(rs) up to sign, since for t=s the coefficient determinant is 1. At r=s=2 the residual matrix is [[d²,d³],[2d,3d²]] and its first determinantal divisor is min(2k,k+v_p(2)), giving the stated exact small-characteristic law.

More generally a marked bank whose residue classes each contain at most two distinct marks has the direct sum of these Smith lists over its separately marked classes (a single mark contributes only unit slots). Proof: monic products for distinct residue classes are comaximal over Z_p, since their reductions are comaximal and their resultants are units. CRT on those products is an isomorphism of the *integral* source box; changes to each centered monomial basis are also integral isomorphisms. This is a reduction to exact collision data, not an archimedean height bound. One cannot infer the latter from the rank or from the determinant valuation alone.

## What the proposed divided lift does, and does not do

If the two marked lifts of p in a comparison ring are p and p−ξ, the difference of their mth powers divided by ξ reduces to m p^(m−1) modulo ξ where this quotient is defined. More generally the coefficients of (p+T)^m are the full divided (Hasse) jet, with jth entry binom(m,j)p^(m−j). These are coefficients relative to a marked translation. The first coefficient cannot be a derivation of the scalars Q_p, because any such derivation kills the integer p. The difference of *multiplicative* lifts has the Leibniz rule after reduction to the common quotient, but additivity has a separate obstruction: if one lift is additive, the obstruction is exactly the other's divided addition defect, with sign depending on the order of subtraction. Thus the marked product rule does not implement linear synthesis over integer sums without checking the addition comparison. Crucially, the Hermite proof above needs actual polynomial Taylor reads in a monic box. It does not assert that a chosen Witt-window packet is one, or that the relevant Lean kernel uses that interpretation. The lift and the uniform height/prime-selection bridge remain separate.

## Older archive moves tested

- [Collatz 27 and its marked ternary deck translation](https://github.com/eliottcassidy2000/math/blob/a579ec3cc517e62d9434e9a25160ad2f9de0dbdf/05-knowledge/results/kaczynski_collatz27_odd_cycle_smith_and_elliptic_three_way_20261212.md): use a shared letter t rather than separate local clocks. Here the inverse series w is exact, whereas lifting the phase clock across residue depth does not claim positive-integer descent.
- [Bad-prime Pollock charts](https://github.com/eliottcassidy2000/math/blob/a2195afef8d952724e9aca95c241e797c17dd0c9/05-knowledge/results/pollock_ternary_bad_primes_complete_local_product_20261210.md): independent charts are cheap only with unit slope or after a justified integral change. The p=2 exceptional jet list is the precise replacement for reusing the odd-prime slope rule.
- [Ternary Golay centroid's global sign](https://github.com/eliottcassidy2000/math/blob/c275ecc75826257b8c213ef6e4a1d746eff3e265/05-knowledge/results/hadamard_ternary_golay_11_centroid_signed_stabilizer_20261212.md): the joint read distinguishes separately admissible recalibrations. Here scaling a raw derivative by 1/p independently at one of the two marks is not a unit Smith operation, even though all considered matrices have the same rational rank.
