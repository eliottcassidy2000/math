# Partial translation gives mean logarithmic density on singular phase slices

**Proved: logarithmic density in mean (and uniformly along a sequence of arbitrarily wide logarithmic ranges almost surely) for a random partial translation with a finite rational palette on the frozen primes.** This does not assert all-scale almost-sure convergence, much less the full [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25). The [full-Haar translation result](https://erdosproblems.ai/wiki/research/erdos_25/translation_dynamics) has stronger almost-sure natural-density conclusions in its setting. The measure below can be singular with respect to full Haar, so that result does not imply this one.

## Phase law

Split the primes arbitrarily into F and R, with local profinite products G_F and G_R. Decompose each modulus m uniquely as ab with a supported on F and b supported on R. To each modulus give:
- a rational anchor c=u/v from a fixed **finite** palette, in lowest terms with v>0 and gcd(a,v)=1;
- an arbitrary target r modulo b, with no compatibility between the targets of different moduli required.

A single z is sampled from Haar on G_R. A rule kills n only when m<=n, n is c modulo a and n−z is r modulo b. Congruence to c modulo a means a divides vn−u. Let K_X(z) be the killed proportion through X with weights 1/n normalized by H_X. Define U in G_F × G_R by the same two cylinder conditions (without the height restriction and with G_R coordinate y in place of n−z), and let beta be its Haar measure. The measure beta is unchanged by translating all rules by the same z in the R coordinates.

Then `E |K_X−beta| -> 0`. In fact all finite L^p norms tend to zero. The conclusion includes the case of an arbitrary coherent sieve whose center is frozen at one integer on F and is Haar on R, with no thinness assumption on F, R, or the moduli.

## Conditional multiple sets

Fix y in G_R. Retain precisely the moduli for which y is r mod b. For each palette entry c=u/v take their a-values to form a set B_c(y), ignoring repetitions. Let S_c(y) be the integers n for which vn−u belongs to the set of multiples of B_c(y). Here divisibility remains the rule when vn−u<=0; changing those finitely many n is harmless.

The [Davenport–Erdős theorem on sets of multiples](https://www.renyi.hu/~p_erdos/1936-04.pdf) says an ordinary multiple set has logarithmic density equal to the supremum of the densities of its finite subunions. Consequently removing a growing finite subunion from the full ordinary multiple set leaves a set whose logarithmic density tends to zero. The same tail has upper logarithmic density bounded by v times as much when pulled back along n↦vn−u: for large n, 1/n=v/(vn−u)+O_c(n^−2), and the sum pulls back only one progression. Thus S_c(y) is approximated in upper logarithmic error by its finite subfamilies. A union bound glues this for the finitely many palette entries.

For a finite prefix of rules, the conditional union is periodic in n, with natural and logarithmic density equal to its measure in G_F, by CRT. Increasing the prefix and using the approximation just proved shows that the full conditional union has logarithmic density
```
 f(y) = Haar_F {x : (x,y) in U}.
```
This works for every y, even if some of the sets B_c(y) have divergent reciprocal sums. The truncations here are actual rule prefixes, so every selected a-value is eventually included.

## Recover the delay without a tail bound in the random coordinates

Write K_X^*(z) for the same killed proportion with the height restriction removed. At each individual n, y=n−z is Haar on G_R. No independence across times n is asserted or needed. Fubini gives
```
 E K_X^* = integral [ harmonic proportion of n in the conditional union at y ] dy.
```
By bounded convergence and the conditional result, this tends to the integral of f, which is beta.

For a finite prefix M, let beta_M be its ambient Haar footprint. Its unactivated killed proportion has period dividing the lcm of the prefix moduli Q_M. The mean on that period is beta_M for every z. Passing to the delayed version changes only a bounded initial segment, uniformly in z. In particular the finite-prefix proportion differs from beta_M by at most O((1+log Q_M)/log X) uniformly for large X: charge n<=Q_M trivially and use summation by parts and discrepancy at most Q_M above that. The full delayed K_X is at least this finite-prefix delayed proportion and at most K_X^*. Hence
```
 0 <= limsup E[(beta−K_X)_+] <= beta−beta_M,
 E|K_X−beta| = E K_X−beta + 2 E[(beta−K_X)_+].
```
Let M increase to infinity, using beta_M↑beta and limsup E K_X<=beta. This proves mean convergence; boundedness gives all finite L^p convergence. The same argument proves mean convergence for K_X^*, and their expected delay loss tends to zero.

## Local maximal control and arbitrarily wide good ranges

Fix A>1. The harmonic numerator of K_Y−K_Y^M (full delayed minus finite-prefix delayed) is nonnegative and increasing in Y. Thus throughout X<=Y<=X^A it is bounded by the numerator at X^A, and
```
 E sup_{X<=Y<=X^A} (K_Y−K_Y^M)
     <= (H_{X^A}/H_X) E (K_{X^A}−K_{X^A}^M).
```
The limsup of the right side is A(beta−beta_M). For fixed M the prefix error tends uniformly to zero throughout the range, so letting M increase proves that the mean of the supremum of |K_Y−beta| tends to zero. This does not require any decorrelation in z.

For any prescribed sequence A_j>1, choose deterministic X_j increasing so quickly that the maximal errors on [X_j,X_j^A_j] are summable in expectation. Then the errors tend to zero uniformly on these ranges almost surely. For a specified countable family of templates on the same split, control the first j at step j to get common ranges. Taking A_j→infinity gives arbitrarily wide ranges in logarithmic scale. In particular the full lower logarithmic killed density is beta almost surely: finite prefixes give the lower bound at every z and the ranges give the upper bound on the liminf. Equivalently the upper logarithmic survivor density is 1−beta almost surely. There is no assertion that the good ranges cover all large scales.

If F contains a prime, the single-integer coherent slice is supported on a full-Haar-null set. If R has divergent prime reciprocal sum, then almost surely it is not a reciprocal-summable first-digit perturbation of *any* rational reference: for each fixed rational c, excluding its finitely many denominator primes, the expected agreeing reciprocal mass in R is at most sum_p 1/p². Countability gives this for all rational c at once. The remaining reciprocal mass, on which disagreement is already visible at the first digit, diverges. This is therefore genuinely a different regime from a small-disagreement comparison.

The remaining target is a maximal bound **over the whole tail of scales**, or a quantitative rate allowing enough overlap of the good ranges. The fixed-range inequality above is not such a bound: its cost depends on A and the selection of X_j can leave arbitrarily large gaps. Rare moving peaks are not ruled out.
