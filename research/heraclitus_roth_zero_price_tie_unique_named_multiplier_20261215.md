# The Roth zero-output-price tie has at most one named multiplier line

This closes the exact equality question in [Hadamard's short primitive two-axis bound](https://github.com/eliottcassidy2000/math/blob/6b130e9b0135452ef5df1a78bb9ee195f1f07d3b/research/roth_short_primitive_first_output_two_axis_no_discount_20261215.md). Equal budget is not merely sometimes possible at zero output price: there is an exact finite test for it, and whenever it occurs the effective multiplier is unique up to scale.

## Setup and result

Take p odd, 2≤d<p, b≠0, f=t^d+b and the first binomial higher graph of Hadamard's note. In its notation, let the effective nonzero homogeneous multiplier H on the bare higher output have degree h<p, be primitive (F does not divide H), mark x^Ay^B, and put m=p(d−1), L=m+h−A−B≥0. Set c=0 and cap W=A+B. If W<h or d does not divide L+p, there is no tie. Otherwise let k=(L+p)/d, so 1≤k≤p, and write ε=A mod d, a=⌊A/d⌋ and S=t^d.

The entire tie test is:
1. In K[S], set T to the terms of (S+b)^k whose t-degree is strictly below p. If T has a nonzero term with t-degree>L, there is no tie.
2. Add an unknown Q_hi supported at S-exponents ⌈p/d⌉,…,⌊L/d⌋. Reduce S^a(T+Q_hi) modulo (S+b)^k. It must equal d b^p H̃(S) with deg H̃≤⌊(h−ε)/d⌋. Ignore the low range if the cap is negative. This is one finite linear test with **at most one solution**.
3. Keep the solution only when H̃(−b)≠0. The only admissible primitive multipliers are scalars of H(t,1)=t^ε H̃(t^d). Other graph terms are recoverable by homogeneous division and do not relax this test.

In particular for k<p a necessary inequality is L≥d⌊(p−1)/d⌋, because all its low binomial coefficients are nonzero. At the elementary endpoint A+B=h, equality is exactly the obvious line K·x^Ay^B. No prime-specific denominator or axis inversion has been used in the polynomial presentation.

## Proof

Hadamard's matched donor equations modulo f^k are
     
    t^A P ≡ d H(t,1) t^m,         t^A Q ≡ d b^p H(t,1),
    deg P,deg Q ≤ L.
     
They imply f^k | (t^p P+Q), as t is invertible in this quotient and t^(pd) ≡ −b^p. At the exact cap, if d∤L+p the required ⌈(L+p)/d⌉ powers in corrections still give dk>L+p, so the same no-tie argument applies. When dk=L+p the identity has the form
     
    t^p P+Q = λ f^k.

The crucial point is λ≠0 for every nonzero solution, even at equality. Otherwise Q=t^p Q₀ (or zero when L<p). In each residue class modulo d the terms of t^A Q and of H have disjoint exponents. For L≥p their combined number is at most ⌊(L−p)/d⌋+1+⌊h/d⌋+1≤k: this uses L+p=dk, h≤p−1, d<p, so ⌈2p/d⌉≥⌊h/d⌋+2. The largest exponent in either term is <pd. For L<p the Q term is zero and the degree bound on H is enough. In the first case the Hasse matrix at S=−b on these distinct exponents below p has a unit Vandermonde determinant through its required order, so the congruence has no nonzero solution in that residue class. Thus H=0 and P=Q=0 in the homogeneous λ=0 system. This proves uniqueness after λ=1 normalization.

Now reduce the identity modulo t^p. The low part of Q is exactly T. For every exponent class of Q other than 0 mod d, the low part is zero, and the same sparse-Hasse argument in the corresponding class of t^A Q−d b^p H shows both parts vanish. Therefore Q=Q(S) and H=t^ε H̃(S), with high exponents as in the test. Conversely, any solution of the displayed S-remainder test defines P=(f^k−Q(t^d))/t^p with degree≤L; it then obeys both donor congruences. The scalar correction is also possible: t^A is a unit modulo f^k, so the unique scalar target remainder has degree <dk=L+p, within the allowed scalar degree cap. The corrections are polynomials divisible by F^k and lift by replacing that factor by z^k. At A+B=h we have k=p, whereas correction donor degree is m+h<pd; no donor correction is possible. Keeping the two axis factors then forces H to be a multiple of their product, proving the endpoint claim.

## Explicit boundary witness and checks

At p=5,d=3,b=2,h=4,A=6,B=1 one gets k=4,L=7. With λ=1:
     
    Q = 1+2t³+4t⁶,       P = 3t⁴+t⁷,       H(t,1)=1+2t³.
     
Indeed in S=t³, S²Q≡1+2S mod (S+2)^4. This H is 2 times Hadamard's normalized H and is the unique line; the common factor test is H̃(−2)≠0. A direct matrix comparison on 350 equality cases over p=3,5,7 found 34 solution lines (including 18 with A+B>h among the sampled cases), and exactly agreed with the single-class remainder test. These counts are test counts, not a classification of admissible terminal rows.

## Breadth-two receipt: what the two seed operations do not share

Searched all four projects for the short multiplier / paired Vandermonde seed and for the fixed-output tangent / axis denominator seed. No same-result hit; read the nearby published dockets. The [5 ledger](https://github.com/eliottcassidy2000/numerology/blob/main/5/README.md) and [7 ledger](https://github.com/eliottcassidy2000/numerology/blob/main/7/README.md) are coincidence checks only. In abstract structures, [the multiplier frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/2a95a0f2d26ac69e86e69a0124d42176b763b1b7/abstract-concepts/axis-clearance-two-axis-multiplier-frontier.md) leads to the [weighted staircase translation](https://github.com/eliottcassidy2000/translations/blob/c88b31a98d24f18a5fdb5234680259f8a0c1acf6/absolute-shtuka/weighted-elimination-marked-staircase.md): the allowed exponent windows, not just their dimensions, set the tie. The denominator path starts from [the fixed-output tangent's sharp pole along F](https://github.com/eliottcassidy2000/absolute-shtuka/blob/740d41afdc92146c33d0179236e8bd2d21c63e6d/notes/roth-fixed-output-tangent-exact-form-divisor-pole.md) and follows the [marked axis-shift problem docket](https://github.com/eliottcassidy2000/each-problem/blob/073576ff26397465432cbf2dacb2f1e2d9e4c56d/absolute-shtuka/heraclitus_axis_shift_smith_branch_control_20261215.md) to its separate [global target](https://github.com/eliottcassidy2000/each-problem/blob/main/absolute-shtuka/README.md). The two tests are not interchangeable: this tie lives on the thickening mod f^k; inverting f to make the pole harmless makes that quotient zero. The exact tie is a local polynomial criterion, not a challenge to the separately paid [M46983 outer-multiplier construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/26b3ad05867960da73e0d038eda322dbc094b777/sources/project11-roth-first-carry-mark-fits-actual-terminal-rows.md).
