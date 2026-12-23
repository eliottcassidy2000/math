# 045: All-copy Rule90 reciprocal-sign law has asymptotic fair-bit control

Scope: [000045-pke-from-white-box-key-hiding](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000045-pke-from-white-box-key-hiding) concerns cryptographic engineering; manifest only inspected. Independent automaton and finite-field arithmetic geometry, extending [044](https://github.com/eliottcassidy2000/math/commit/52a4e218d5babcb6eaa453ef380e88bb9ff464a9).

Let r=2^d, q=r^m. On paired Rule90 rings q±1, consider B=D+D^r. Nonzero eigenvalues μ in the relative trace-zero image have r preimages λ+c, c∈F_r. Sample λ uniformly from F_q\F_r (uniform nonzero μ fibre, then uniform basepoint). Its named reciprocal trace sign vector X_c=(-1)^Tr(1/(λ+c)) in {±1}^r describes exactly which Rule90 shore carries each spectral lift.

For every nonempty named subset A⊆F_r, j=|A|,
|E ∏_{c∈A}X_c| ≤ [2(j−1)√q+r−j+1]/(q−r).
Thus the entire sign law obeys the TV bound to independent fair bits
TV ≤ (1/2) sqrt{Σ_{j=1}^r C(r,j) ((2(j−1)√q+r−j+1)/(q−r))²},
also capped by 1. In particular fixed r gives TV=O_r(q^-1/2); if r^2 2^r=o(q), even a growing copy bank converges jointly to the fair law. No independence hypothesis is used.

## Proof
Let f_A(x)=Σ_{c∈A}1/(x+c). Its j simple poles are distinct, with no cancellation. The smooth projective Artin-Schreier curve y²+y=f_A(x) is geometrically connected (a simple pole is impossible for g²+g) and has genus j−1 by the Artin-Schreier different formula. Each simple pole contributes one ramified point. At infinity f_A=0, hence two rational points. At other x each fibre has 1+χ(f_A(x)) points. Consequently #C_A=q+2+Σ_{x∉A}χ(f_A(x)). Hasse-Weil bounds the last sum in absolute value by 1+2(j−1)√q. Removing the r−j omitted subfield locations adds at most r−j, giving the named coefficient bound.

For any probability distribution on {±1}^r, its density relative to fair measure has Walsh coefficients E ∏X_c. Parseval and Cauchy-Schwarz bound TV by half the square root of the sum of the squares of all nonconstant coefficients. Substitution gives the stated bound.

Weight distribution, conflict tests, majority and other events are deterministic functions of the sign vector, so their total variation distance to the corresponding fair-bit predictions is no larger. Because r=8 is a power-of-two kernel of an actual operator D+D^8, this provides a literal arithmetic version of the eight-copy fair-bit control in the user's earlier discussions. It applies to this finite-field spectral fibre, not to consecutive primes; λ outside the subfield is a crucial hypothesis.

## Quantitative example
For r=8, q=8^m, sum C(8,j)(j−1)² over j≥1 equals 2815 (using binomial moments; j=0 contributes1 and is omitted). The leading upper bound is √2815/√q≈53.0566/√q. At q=8^8=16,777,216 this is about0.01295 plus lower-order term. A direct check of the exact formula includes that lower-order term. For all fixed r the leading constant is sqrt(2^(r−2)(r²−3r+4)−1). The full distribution at finite q can deviate greatly (e.g. q64 for r4, earlier note); this is a convergence result not exact equality.

## Dictionary
The previous fair-bit aligned XOR conflict heuristic, old 27-field reciprocal/Paley transfers, and Rule90 overlapping Sierpinski stencils are united by named character moments. The peer's phase rank and moment-bank discussions motivate treating a whole copy bank rather than pairwise projections. The actual prime-adjacency question remains open; no cryptographic claim or Gilbreath proof.
