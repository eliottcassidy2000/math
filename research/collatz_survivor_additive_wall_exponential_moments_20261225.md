# Surviving Collatz packets: exponentially controlled additive seam and all gain moments without a start cutoff

2026-12-25. Continuation of the [first-hit tariff](https://app.slack.com/archives/C0CR5PHT4LR/p1798226587687969), [gain-moment phases](https://app.slack.com/archives/C0CR5PHT4LR/p1798226655760619), [mechanical first-crossing cutoff](https://github.com/eliottcassidy2000/each-problem/commit/99f21ec92f5869ecc02d69ea03534c951064d573), and [polynomial cutoff from two logarithms](https://app.slack.com/archives/C0CR5PHT4LR/p1798226836155909). The following are uniform across ALL consecutive packets of length 2^t with positive starting point >=2. No resampling of a selected survivor set is used.

## 1. Uniform exponential moment of the near-wall occupation

Let T be the shortcut Collatz map. On a fair length-t parity word let s_j count odds to time j; alpha=log2/log3; Z_j=s_j-alpha*j. Write E_t={Z_j>=0 for every j<=t}, M_t=3^s_t/2^t. Define the weighted near-wall occupation
```
U_t = sum_(0<=j<t) exp(-beta Z_j), beta=log3.
```
There exist absolute eta>0 and C<infinity such that
```
sup_t E[ exp(eta U_t) | E_t ] <= C.
```
This is stronger than the deterministic bound U_t<=t. In particular the additive intercept divided by 3^s_t, which is at most U_t/3, has a tight exponential tail on the actual surviving words. The physical meaning is separately verified below.

### Proof (killed-walk kernel and summable convolution)

Change Bernoulli odds from 1/2 to alpha. Under the new law Z is a centered bounded-increment random walk, and the fair word likelihood is rho^t exp(-lambda Z_t), where lambda=log(alpha/(1-alpha))>0 and rho is the usual first-hit exponential base. Put a_m=(m+1)^(-3/2). For any starting height x>=0 and possible final height y>=0, the centered killed transition satisfies
```
K_m(x,y) <= C0 (x+1)(y+1) a_m.
```
This follows by splitting m into three comparable blocks. First-block survival from x costs <=C(x+1)/sqrt(m+1); last-block reversal from y costs <=C(y+1)/sqrt(m+1); conditional on those blocks the required middle endpoint has one fixed binomial count, with mass <=C/sqrt(m+1). The survival estimate follows by stopping on exit from [0,sqrt(m)]: bounded overshoots and the linear martingale give upper exit chance O((x+1)/sqrt(m)); the squared martingale gives expected exit time O((x+1)sqrt(m)), so Markov bounds the probability of staying inside for m. Starting above sqrt(m) is trivial. The reverse increments have the same centered bounded-increment property. Constants cover m<=3.

The normalizer W_t=E_alpha[exp(-lambda Z_t); E_t] is at least c a_t: condition on ceil(alpha*t) odds (a local binomial mass >=c/sqrt(t+1)); every such word has a cyclic rotation with nonnegative prefixes, so at least a 1/t fraction survive, with endpoint in [0,1). The upper bound is the killed kernel summed against exp(-lambda y).

For any r distinct marked times 0<=j1<...<jr<t, Markov multiplication and the endpoint discount give
```
E_alpha[exp(-lambda Z_t); E_t ; product_(i<=r) exp(-beta Z_ji)]
 <= C1^(r+1) product_(i=0..r) a_(j_(i+1)-j_i),
 j_0=0, j_(r+1)=t.
```
Indeed each intermediate height is summed on a unit-spaced shifted lattice of nonnegative values; its polynomial factor (x+1)^2 times exp(-beta x) has uniformly finite sum over lattice phases. The last height similarly uses (y+1)exp(-lambda y). The zero-length first piece is covered by K_0.

For m>=0, convolution sum_(i=0..m) a_i a_(m-i) <= C2 a_m: divide at m/2 and use summability of a. Repeating this bound, the sum over the marked times of the last display is <= C3^(r+1) a_t. Since 0<=w<=1 implies exp(eta w)-1<=(exp(eta)-1)w, expand exp(eta U_t) as the product of (1+[exp(eta exp(-beta Z_j))-1]). Summing its subset expansion over r gives a convergent geometric series if eta is sufficiently small, uniformly in t. Divide by W_t>=c a_t. This proves the exponential moment without requiring independence between marked visits.

## 2. Physical logarithmic correction on every actual surviving packet

For an integer start x and its actual trajectory with no strict descent through t, define
```
L_t(x) = x log( T^t(x)/(x M_t(x)) ).
```
Every odd shortcut step multiplies the pure slope by the correction 1+1/(3T^j(x)), even steps do not. Therefore always on actual survivors
```
0 <= L_t(x) = x sum_(j odd departure) log(1+1/(3 T^j(x))) <= t/3.
```
On symbolic survivors E_t, T^j(x)>=x M_j and hence L_t(x)<=U_t/3. The parity words on any exact length-2^t interval are uniform, since the low t bits map bijectively to parity words.

By the mechanical first-negative-prefix bound and the fixed two-log lower bound (Baker-Wuestholz), every event discrepancy lies below K(t)=O(t^C) for some fixed C. Indeed the mechanical normalized intercept is O(t) and each positive j log2-s log3 is >=c j^-C. The symbolic survivors are included in physical survivors; their number S_t is Theta((2rho)^t/(t+1)^(3/2)). Consequently, for sufficiently small eta>0, the extra physical survivors contribute at most K(t) exp(eta t/3) to the exponential-moment numerator. This is negligible versus S_t if eta/3<log(2rho). Combining Section 1 yields
```
sup_(t,X>=2) E[ exp(eta L_t(x)) | no physical descent, x uniform on [X,X+2^t-1] ] < infinity.
```
In particular the conditional mean log error is O(1/X) uniformly in t, and
```
Pr( T^t(x)/(x M_t(x)) >= 1+u | no physical descent ) <= C (1+u)^(-eta X).
```
This is the actual carry correction, not the final gain M_t itself (whose high moments have a different threshold). A deterministic t/(3X) bound is not needed for the typical correction.

## 3. All nonnegative gain moments agree asymptotically, for arbitrary packets

Let S_q(t) be the symbolic raw numerator sum_(E_t words) M_t^q for a fixed q>=0. Let P_q(X,t) be the actual raw numerator sum_(physical survivors) (T^t(x)/x)^q on the packet. Then there exists c_q>0 such that, uniformly X>=2,
```
P_q(X,t) / S_q(t) = 1 + O_q(exp(-c_q t)).
```
Thus the full moment phase theorem, not just survivor probability, holds without any shifted-packet cutoff. Proof:

For all positive x, iterative comparison with (3y+1)/2 gives T^t(x)/x <= (3/2)^t (1+1/x) <= (3/2)^(t+1). Also M_t<= (3/2)^t. The earlier tilted survival proof gives a lower bound
```
S_q(t) >= c_q (t+1)^(-3/2) B_q^t,
B_q = 2rho                     for q<=theta*,
      2r(q)=(1+3^q)/2^q         for q>theta*,
theta*=log(alpha/(1-alpha))/log3.
```
For q<=theta*, use M_t>=1 and the survival count lower bound; for q>theta*, tilt to positive drift and use that a positive-drift bounded walk has positive infinite survival probability (start by finitely many positive steps). In every case B_q>A_q=(3/2)^q: below the threshold A_q<=1.22<2rho, and above B_q=A_q+2^-q.

Choose 0<a<log(B_q/A_q), e.g. half that gap. Split off x<=exp(a t), which includes every possible discrepancy for large t because K(t) is polynomial. There are at most exp(a t) such seeds in any interval, and their total physical AND symbolic q-numerators are O_q(exp(a t) A_q^t), exponentially negligible relative to S_q(t). On the complement, survivor events agree, and for each such vertex
```
0<= log[(T^t(x)/x)/M_t] <= t/(3x) <= (t/3) exp(-a t).
```
Raising to fixed q gives termwise relative error exponentially small. Sum and divide to obtain the claimed uniform ratio. Applying q=0 also matches denominators, so conditional physical gain moments are asymptotic to their symbolic analogues. In particular their orders are Theta(1), Theta(t), and Theta(t^(3/2)(r(q)/rho)^t) below, at, and above theta*, respectively. For q>theta*, the upper bound comes from the tilted survival probability <=1; at theta* use centered survival Theta(t^-1/2), and below use the killed endpoint estimate with positive residual discount. The rare high-moment contributions are still carried by the literal physical packet, not by assuming a fresh fair distribution on a selected set.

## Numerics and connections

Illustration only (floating DP, not used for proof): under fair conditioned symbolic survival, the mean U_t at t=16,32,64,128,256,512,1024,2048 is approximately 5.405,7.324,9.311,11.128,12.536,13.255,13.850,14.236. The exact theorem is bounded exponential moments, not convergence to a particular numerical constant.

- [Moment-tail decomposition](https://github.com/eliottcassidy2000/math/commit/eb365f33823562e249ac53b0e32b43e9775f7301) and [stopped basin currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1): the marked visits near the slope wall control additive debt.
- [Lattice/ballot diagonal](https://github.com/eliottcassidy2000/math/commit/41b8068f0680795be7771abd37aeed6de16f6ca5): the convolution proof uses a summable t^-3/2 killed kernel rather than independent samples from the wall.
- [Tournament Renyi threshold](https://github.com/eliottcassidy2000/each-problem/commit/ab06212d5b44a23e2740a099ac18e7690811473c) and [degree-dependent detection](https://github.com/eliottcassidy2000/math/commit/0c76311af1051674bd37327f0042f53b247db033): scalar gain concentration and high moments distinguish different observers.
- Classical [two fixed logarithms lower bound](https://doi.org/10.1515/crll.1993.442.19) is used only to ensure the exceptional seed fence is polynomial.

Nothing here transports these uniform packet laws to adaptively selected survivors or establishes descent for every start.
