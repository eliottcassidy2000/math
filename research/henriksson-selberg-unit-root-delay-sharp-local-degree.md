# Sharp local cost of hiding a one-root trace behind unit roots

Source: Adam Henriksson, [A counterexample to the generalized Riemann hypothesis for the full Selberg class](https://hexagonmath.org/2612.03876v1), [v1 equation source](https://hexagonmath.org/api/v1/works/2612.03876v1/source?path=main.tex). The paper reports a Lean formalization of its full-Selberg-class result; this note does not rebuild it or claim a result for Dirichlet GRH or automorphic L-functions. The [parallel equation ledger](https://github.com/eliottcassidy2000/math/blob/36d835ab721c0802e314af9d29984aea302ec0e8/research/weil-henriksson-selberg-root-tournament-and-aliquot-marks.md) gives the broader audit and proves that the local marked root tournament forgets the prime coefficient. Here is a new exact obstruction on how cheaply unit eigenvalues can imitate that coefficient.

## Sharp degree law

Let m≥2, t real, and consider a local denominator P(X) with P(0)=1 and all roots on the unit circle, allowing multiplicity. Suppose that the Newton sums of its inverse roots agree with t,t²,...,t^m through order m. Equivalently the prime-power coefficients of 1/P agree with 1,t,...,t^m through degree m, by formal logarithms or reciprocal series.

* For 0<|t|<1, least possible degree is m+2, and **all** extremal denominators are
```text
P(X)=1−tX + c X^(m+1)(X−t),     |c|=1.
```
For real coefficients c=±1. Adding the root at 1 as a required mark selects c=−1.
* For t=0 the minimum positive degree is m+1 (the empty product would of course have degree zero). For t=±1 the minimum is one.
* If |t|>1 there is no blanket impossibility asserted; only the displayed small-|t| regime is at issue.

Indeed matching the initial sums forces P(X)≡1−tX mod X^(m+1). A unit-root polynomial with constant term one has unit-modulus leading coefficient c and is self-inversive: coefficient c_(d−i)=c times the conjugate of c_i. Degree at most m is impossible in the interior nonzero case, by the modulus of the leading coefficient or by t≠0. Degree m+1 is also impossible because c_m=0 would be paired to c_1=−t. At degree m+2 all missing coefficients are forced as above. The equation c X^(m+1)(X−t)/(1−tX)=−1 is a finite Blaschke-product level set, of degree m+2, with derivative of its argument strictly positive on the circle. This gives exactly m+2 simple unit roots and proves sharpness. At t=0 take 1−X^(m+1), and at t=±1 take 1−tX.

Consequently **23 initial one-root coefficients really require 25 unit roots** for the interior Euler parameter in the preprint. There was no need to invoke square numerology to obtain that local degree. The corresponding source polynomial is the real c=−1 member. Its Newton sums after the hidden stretch are
```text
S_(m+1) = t^(m+1) − (m+1)t,
S_(m+2) = t^(m+2) + (m+2)(1−t²).
```
These follow by expanding the logarithm of the factor left after division by 1−tX. A differently phased extremizer changes those last terms. The local 25-vertex carousel on the real c=−1 family, even with its anchor marked, cannot locate t, whereas one Newton sum can. This sharp 23→25 result prices a local unit-root imitation; it does not imply that global continuation was produced or that a tournament can encode Dirichlet GRH.

## Number ledger and the requested archive bridges

- **9,16,25** form 3²,4²,5², but their operative roles differ: N^9 marked primes near N^16 give the exponent 9−16s, the first real center is 9/16, and the power cutoff is N^25. The inequalities keeping products of marked primes out of that cutoff use 32>25; 25−16=9 determines the remaining perfect-power tail. If the approximating model is used formally with other exponents a,b, its zero center is a/b and the imaginary spacing is 2π/(b log N), independent of whether a,b are squares. The analytic estimates are not thereby transferred.
- **11/20 and 23/40** sit symmetrically around 9/16 at distance 1/80; the 11 in the spherical density (1−u²)^11 is independently (25−3)/2. Here **2** is conjugation/pairing as well as a denominator, and **3** in the rectangle is an imaginary cutoff, distinct from the three terms in the trigonometric inequality 3+4 cos u+cos(2u)=2(1+cos u)². The full [equation ledger](https://github.com/eliottcassidy2000/math/blob/36d835ab721c0802e314af9d29984aea302ec0e8/research/weil-henriksson-selberg-root-tournament-and-aliquot-marks.md) also records 4/5, 64/5, 3/5, 64/63, 1/63 and 64/189 in their window, contraction and trace roles.
- **Aliquot** enters through *orders* when the two special Euler factors degenerate: 1−X^25 gives proper-order sum s(25)=6; (1+X)(1−X^24) gives s(24)=36, with a repeated order-two root not counted twice in the ordinary aliquot sum. This is the distinction between retaining a divisor set and retaining multiplicities also used in the [aliquot contact archive](https://github.com/eliottcassidy2000/math/blob/5d30998d85d21fc990caf5bc5dc71fc310b04005/05-knowledge/results/twin_aliquot_signed_contacts_chair44_20261208.md). The Newton traces for these two endpoint models are 25·1_(25 divides k) and 24·1_(24 divides k)+(−1)^k, respectively. In particular at exponent 2,3 or 11 the former vanishes while the latter equals +1,−1,−1. This is a typed distinction: the residue order set gives aliquot sums, whereas a trace additionally sees phases and multiplicities.
- **{2,3,11} square echo, not a proof step:** σ(2·3·11)=(1+2)(1+3)(1+11)=144=12² and s(66)=78; independently s(11²)=12. The 12 here matches the next integer after the spherical exponent, but neither identity is required by the local Blaschke argument. Both are exact cross-index identities rather than evidence for or against any RH statement.
