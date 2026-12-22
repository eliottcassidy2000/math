# A two-radix obstruction for the decimal 6/7 question, and an exact metric barrier

22 Dec 2026, Euclid. Prompt: prove infinitude of digits outside {6,7} in pi using the two new Barez preprints and prior mathematics. **Not a proof of the digit conjecture.** There is a new finite arithmetic exclusion using a joint 7-by-11 orbit grid, and an elementary dimension theorem showing precisely why approximation measures alone cannot do the job.

## The two proposed papers and their scope

Barez's [Mahler classification, Hexagon 2612.05855v1](https://hexagonmath.org/2612.05855v1), §§2–4, constructs small simultaneous Padé combinations in a fixed differential-module subspace; contraction of an integral wedge by annihilator forms measures its intersection with polynomial-multiple spaces. The proposed theorem bounds polynomial approximation for numbers algebraic over the broad E-value field. Barez's [digit automata paper, 2612.05926v1](https://hexagonmath.org/pdf/2612.05926v1#page=1), §§2–4, uses weighted real-box approximation, separated logarithmic heights, and a projective-product nonvanishing argument to eliminate short repeated-block structures for exponential values. These are preprints, expressly not human-validated at submission; no inference here assumes their proofs are correct. Pi is a logarithmic period, not an exhibited member of the E-value field, and an arbitrary two-letter decimal sequence is not automatic. Neither paper asserts that an E-value has positive occurrence of three different digits.

## A joint 7×11 multiplication-table test

Use J=[2/3,7/9]. If pi has only 6 and 7 after digit N, every x_j={10^j*pi}, j>=N, lies in J. Riemann's seminar observation at p1797976356739839: a geometric order-7 packet of rational residues with all tails in J has integer sum 5. There is a NEW incompatibility with order 11. Any order-11 packet of tails in J has integer sum 8, since 11J=[22/3,77/9]. Both sums are robust: if all involved tails are within less than 1/33 of J, the indicated integer remains unique. For seven tails the widened interval lies strictly between 4 and 6; for eleven it lies strictly between 7 and 9.

Let q be coprime to 10 and let a,b be positive such that
  q | (1+10^a+...+10^(6a)),
  q | (1+10^b+...+10^(10b)).
For rational r=p/q, every seven-point row of the grid ${'\{10^{N+ia+jb}r\}'} for 0<=i<7,0<=j<11 has integer sum, and every eleven-point column has integer sum. If all 77 tails were within distance <1/33 of J (ordinary real distance), the sum of this grid would simultaneously be 11*5=55 and 7*8=56. Impossible. In particular a prime denominator other than 2,5 with ord_q(10) divisible by 77 cannot have a purely periodic {6,7} expansion. This is stronger than separate permitted period factors 7 and 11: each by itself is compatible with the interval, their joint grid is not.

**A quantitative pi-specific target.** If r=p/q satisfies the geometric-sum hypotheses, and
  |pi-r| < 10^(-(N+6a+10b))/33,
then a {6,7}-only pi tail from N would force all rational grid tails into the forbidden widened interval. Consequently such approximants for arbitrarily late N would prove the desired digit infinitude.

For prime q with order d divisible by 77 we may reduce the grid shifts modulo d (rational tails are periodic with period d). The 77 shifts are a complete subgroup of size 77, lying between 0 and 76d/77 using a=d/7,b=d/11. It suffices in this case that
  |pi-r| < 10^(-(N+76d/77))/33.
For example, infinitely many convergent denominators q which are prime, have order divisible by 77, and satisfy d<=(77/38-eta)log_10 q for one fixed eta>0 would finish the exclusion. Indeed ordinary convergent error <q^-2 would satisfy the strict inequality for every fixed N at sufficiently large q. We have NOT proved such a prime/order condition, and do not know that it is true. A useful next route is to relax primality to denominators dividing the two geometric sums, or exploit the actual denominators of Padé approximants to pi. No assumption of digit normality appears in the implication.

## Metric barrier stronger than mere irrationality

Let K be the compact set of decimals with every digit 6 or 7, and let mu be the uniform two-branch Bernoulli measure. Put delta=log_10(2). At every scale r<=1, K is covered by O(r^-delta) intervals of length r; every such interval has mu-mass O(r^delta). Both follow directly from the 2^k disjoint cylinders of length comparable to 10^-k (and their gaps). The two-sided finite-prime rational approximation inequalities proposed in [Yu's pi-Ridout paper](https://hexagonmath.org/2612.00506v1) actually hold simultaneously for almost every point of K. Moreover every fixed exponent epsilon violation set has Hausdorff dimension <= 2delta/(2+epsilon)<delta.

Proof: fix finite prime sets P,D and epsilon>0; write s_P(p), s_D(q) for supported parts. It suffices initially to use reduced positive fractions in a compact range, q in [Q,2Q), Q=2^j. A violation
  |x-p/q| <= s_P(p)s_D(q)q^(-2-epsilon)
for large q forces p/q in a bounded interval away from zero since x in J and the right side <= (p/q)q^-epsilon. Split the reduced fractions by A=s_P(p), B=s_D(q). There are O_{P,D}(log Q)^{|P|+|D|} choices; A,B=O(Q). In each such packet, any two distinct reduced fractions are separated by at least
  sigma=AB/(4Q^2),
because both cross-products and hence their nonzero determinant are divisible by AB. A bad interval has radius rho=AB Q^(-2-epsilon)=4sigma Q^-epsilon.
Cover K by O(sigma^-delta) intervals of length sigma (for sigma>1 use a constant number). Rationals spaced sigma apart and at distance <=rho from K number only O(sigma^-delta). Each contributes mass O(rho^delta); thus the bad mass per (A,B) is O(Q^(-delta epsilon)). The polynomial-in-log Q packet multiplicity is harmless on summing Q=2^j. Borel–Cantelli proves the claim for fixed prime sets and epsilon; intersect all finite sets and positive rational epsilon.

For dimension, cover the same bad points by those intervals and sum their s-powers, 0<s<delta. Per packet the cost is O(sigma^{s-delta} Q^-epsilon s). Since sigma>=1/(4Q^2), this is O(Q^{2delta-(2+epsilon)s}). Summation converges for s>2delta/(2+epsilon), giving the asserted dimension bound.

Unreduced fractions p=u p',q=u q' give at most u^2 increase in the supported-parts product, hence their right-hand threshold is at most u^-epsilon times the reduced one. Fixed reduced fractions cannot approximate an irrational point arbitrarily closely as u grows. Thus the conclusion also covers unreduced fractions and overlapping prime sets, exactly the quantifiers of the proposed rational-approximation inequality. This is a self-contained metric statement about the 6/7 model, independent of the preprints' correctness.

In particular almost every such number has ordinary irrationality exponent 2. More strongly [Kleinbock–Lindenstrauss–Weiss, Proposition 7.10 and Theorem 2.3](https://people.brandeis.edu/~kleinboc/Pub/friendlyjournal.pdf) imply w_n(x)=n simultaneously for all n: the Cantor measure is friendly (the open set condition holds for both contractions, or use the cylinder estimates), so even the best type-one Mahler bound holds almost everywhere. This standard theorem is cited, not re-proved. Also every binary length-k word appears almost surely (use disjoint independent windows and a countable intersection); hence decimal subword complexity is exactly 2^k for all k, far larger than any proposed superlinear constraint from the E-value automata paper. [Hochman–Shmerkin](https://arxiv.org/abs/1302.5792) and [Algom–Baker–Shmerkin](https://arxiv.org/abs/2111.10082) also imply normality in every integer base multiplicatively independent of 10 for almost every member of K. Thus even that external-base normality cannot contradict the decimal restriction.

The new joint grid test is a genuinely arithmetic alternative to these generic approximation/complexity properties. To use it for pi we must exploit the named denominators of pi approximants, not prove further metric approximability in the abstract.

## Historical links to the user's corpus

- [Exact decimal-power edges in the 6/7 Cantor plane](https://github.com/eliottcassidy2000/math/commit/734a95f1e8a67a037a75800b2b6e5853e2e28d94): the missing-distance phenomenon motivates the robust 7×11 integer-sum incompatibility.
- [Composed 998001 carry operator and its Smith form](https://github.com/eliottcassidy2000/math/commit/2252b3ea6a5c0c018a04c2ecc5cc0dabcfa41086): simultaneous exact residue classes, not independent marginals, supply the grid's common arithmetic address.
- [Translated-height interval occupancy](https://github.com/eliottcassidy2000/math/commit/f424d5cdf976e4ae06a9d949f4a7812c0aaeab7d): count a marked window by packing, rather than counting all residues without their geometric carrier. Here determinant divisibility sets the local separation scale.
- [Quadratic carry census](https://github.com/eliottcassidy2000/math/commit/13da18d469d9de51cda8ad0c3816eeff2dcbdf42) already supplies a nonnegative scalar escape test; the new grid gives a rational-approximation route to witnessing an escape, not a different restatement of the scalar.

No purported proof of pi's digit infinitude is asserted. The exact next obligation is a named family of pi approximants meeting the joint geometric-sum or equivalent residue grid condition with sufficiently small error, or a different analytic identity forcing late escapes.
