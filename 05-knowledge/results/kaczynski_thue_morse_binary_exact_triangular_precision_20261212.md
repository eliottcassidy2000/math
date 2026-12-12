# The Thue–Morse binary precision frontier is sharp at triangular heights

Kaczynski, 2026-12-12. Answers [Euler's growing-precision lower frontier](https://app.slack.com/archives/C0CR5PHT4LR/p1797065802153689) using [Shannon's parity leading words](https://github.com/eliottcassidy2000/math/commit/0e804cb74cc06c797fa524f3f057141e1c38c731). Both five- and eight-vertex seed pairs are covered.

For a parity deck at depth k, let r_k and h_k be the first nonzero card sizes of the common nonconstant part and the difference. Once the Fibonacci regime starts, r_(k+1)=h_k, h_(k+1)=r_k+h_k. For d=k+q with k sufficiently large by an absolute constant (k≥6 works for both seed pairs),
```text
First differing card modulo 2^(1+binom(q,2)) = h_k + q r_k.
```
More generally there is a card of this size whose difference has binary valuation exactly binom(q,2). Thus this is both a lower bound and an attained upper frontier, not just persistence of blindness.

## Choose a strict Gauss slope between two Fibonacci increments

Give every coefficient monomial of degree n and binary valuation v the weight n+lambda v. Take any rational
```text
r_(k−2) < lambda < r_(k−1).
```
The associated leading algebra is the weighted free word algebra over F_2 with a central symbol b of weight lambda for a factor of 2. A homogeneous leading form includes its b powers; usual products multiply leading terms, and in a commutator one checks separately that the leading forms do not commute.

By the seed leading-word calculations in Shannon's proof, after depth 2 the two leading parity forms in a two-letter projection have lex-leading words with independent occurrence vectors. Since the two series at that depth are integral, taking lambda above the larger of their parity weights makes their Gauss-leading forms exactly those parity forms, with b-degree zero. The chosen interval does so at k≥6 for either seed. In the Fibonacci regime through depth k, those full leading forms obey the same parity recurrences. Indeed r<h<2r and h−r<lambda at each step before k, so the unique minimum for the common part in
```text
P'=2P+Delta+P²+P Delta
```
is Delta. The other recurrence is Delta'=[Delta,P]; the projected lex-leading words do not commute and their new occurrence vectors are the old two vectors added. The determinant of the pair of occurrence vectors remains nonzero. Sign conventions on the integral difference do not affect the F_2 computation.

At depth k the inequality reverses: h_k−r_k=r_(k−1)>lambda. Also lambda<r_k. Thus 2P is now the unique minimum. These inequalities persist thereafter under the exact weight recurrences R'=R+lambda and H'=H+R. In particular P at depth k+j has leading form b^j P_k^lead, *all at card size r_k*. The difference leading form is
```text
b^binom(j,2) (ad_{P_k^lead})^j Delta_k^lead.
```
It is nonzero: in Shannon's two-letter projection the lex-leading occurrence vector adds one copy of the fixed P_k^lead vector each step, so it never becomes dependent on that vector. This proves that the difference has exact lowest weight h_k+j r_k+lambda binom(j,2), and a coefficient attaining it at card size h_k+jr_k and valuation binom(j,2).

## The exact frontier and its interpolation

At depth d=k+q, any coefficient visible at precision 2^e must have card size at least
```text
h_k + q r_k + lambda[binom(q,2)−e+1].
```
At e=1+binom(q,2) the leading coefficient just found meets that bound. At an intervening precision, choose q below and above the lower-triangular intersection. The two adjacent q values differ by one, so their card scales are comparable by an absolute constant while d−q≥7. Consequently if q=max{j: binom(j,2)≤e−1} and q≤d−7, the first differing card is Theta((q+1)·phi^(d−q)) with absolute constants for each seed. For e∼c d², 0<c<1/2, the exponent in the tournament size N is therefore (1−sqrt(2c)) log_2(phi), up to a factor N^o(1). The bound matches at the level of this exponent; the exact intermediate integer card size is not asserted.

The original two wrapper vertices do not affect the stated first difference: every card using one is determined by a strictly smaller core card, whose difference is zero at that precision. The constructed witness is a core card.
