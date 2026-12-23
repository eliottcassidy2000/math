# Collatz shell survivors: marked terminal-height law and a moment phase transition

2026-12-23. Fermat's [dyadic-shell ballot guard](https://app.slack.com/archives/C0CR5PHT4LR/p1797986319265369) identifies the actual positive integer roots in [2^L,2^(L+1)) whose signed shortcut orbit has no earlier drop through L steps: for sufficiently large L (fixed odd c in 3x+c), their parity words satisfy a_k>alpha*k for every 1<=k<=L, alpha=log(2)/log(3). This note takes that exact marked guard as input. It proves considerably more than the survivor count: the complete surviving terminal-height law, its phase-dependent power tail, and an exact moment threshold. It makes no assumption of independent infinite integer orbits.

Let D_(n,a) count positive-prefix words of length n with a odd steps, D_n=sum_a D_(n,a), delta_n=ceil(alpha*n)-alpha*n, x=a-alpha*n>0. Let lambda=exp(H(alpha))=1.9318131064..., r=(1-alpha)/alpha, t*=log(1/r), and beta*=t*/log 3=0.48807713209.... Entropy H uses natural logs. By the same marked formula as the ballot guard, the actual terminal height ratio on a surviving root satisfies
  T_c^L(m)/m = 3^x exp(O_c(L 2^-L)),
uniformly over all survivors: before the endpoint every orbit height is at least m, and each odd step contributes the logarithmic correction log(1+c/(3m_i)). The following results concern this actual ratio at the one-shell horizon, not eventual convergence.

## 1. Marked bivariate Spitzer identity
Introduce an endpoint additive coordinate x. Define a positive measure on x at each n>=1:
  A_n({x}) = (1/n) binom(n,a) lambda^-n, x=a-alpha*n>0.
Similarly let d_n({x})=D_(n,a)lambda^-n and d_0 be unit mass at zero. In the time/height convolution algebra, the word-counting identity is
  d = exp_*(A) = sum_(m>=0) A^{*m}/m!.
This is the positive-part Spitzer cycle identity with endpoint weights retained. It follows directly from the usual scalar identity for arbitrary Bernoulli parameter p (or a formal variable u per odd step): the weight of a word is multiplicative under concatenation and precisely labels the endpoint. See [Spitzer's original combinatorial lemma](https://doi.org/10.1090/S0002-9947-1956-0079851-X).

Local Stirling, uniformly for 0<x<=M fixed, gives
  n^(3/2) A_n({x}) = K r^x + o(1), K=[2pi alpha(1-alpha)]^-1/2.
The support restriction a=alpha*n+x integer is always understood. Moreover the total variation norm of A_n is O(n^-3/2), and for any fixed t<t*, the tilted norm sum_x exp(tx)A_n({x}) is also O_t(n^-3/2). To see the bound, start at a=ceil(alpha*n): the binomial ratio from adding one odd step is <=r, and geometric summation applies since r exp(t)<1. The first binomial term is bounded above and below by constants times lambda^n/sqrt(n), uniformly in the fractional phase.

## 2. Uniform local endpoint asymptotic
For any fixed M, uniformly over available x in (0,M],
  n^(3/2) d_n({x}) = K r^x W(x)+o(1),
  W(x) = sum_(k>=0) sum_(y<x) r^-y d_k({y}).
The strict inequality is essential. A short proof retaining the exact phase: for each fixed convolution order m, at least one time index is >=n/m. The part where all possible such choices leave more than K0 remaining time is bounded, after scaling by n^(3/2), by
  const*m^(5/2) sum_(total remaining time>K0) product of ||A_j||.
It tends to zero as K0 tends to infinity, using summability. Otherwise the one long index is uniquely n-k with k<=K0 once n>2K0. Apply the local Stirling formula on x-y>0 (the actual support; both original endpoints are preserved). There are m choices of the long index. The factorial m! therefore turns the remaining m-1 short factors into exp_*(A); this gives exactly W(x). Interchange of the sum over m is justified by the bound const*m^(5/2)||A||_1^(m-1)/m!, summable. The error is uniform on 0<x<=M because the long-index approximation is uniform, with the exact cutoff y<x never approximated. This proves the local law even when phases approach a jump arbitrarily closely.

## 3. The renewal function is a literal marked record counter
Tilt each ballot word to iid Bernoulli(alpha) increments Y=B-alpha. Its probability is lambda^-k r^-y, where y is its positive terminal excess. Therefore
  r^-y d_k({y}) = P_alpha(S_1,...,S_k>0, S_k=y).
Reverse the finite word. Positive prefixes become the event that S_k is a strict record maximum relative to all earlier times (including zero), with exactly the same endpoint. Thus W(x) counts the expected strict ascending records of height <x, including the initial height 0.

The successive strict record-height increments are iid by the strong Markov property, and each lies in (0,1-alpha]. They exist almost surely: a zero-mean bounded Bernoulli walk reaches an arbitrary positive level A almost surely by stopping on exiting [-B,A] and letting B grow; the exit has finite expectation (runs of identical bits), and the optional-stopping lower bound for upper exit tends to 1. The record-height mean mu belongs to (0,1-alpha], and mu>=alpha(1-alpha) because the very first step is positive with probability alpha. Let tau be the first cumulative record height >=x; then W(x)=E tau. Wald and the bounded overshoot give the explicit, uniform renewal bracket
  x/mu <= W(x) <= (x+1-alpha)/mu.
The expectation is finite since each new record increment has positive probability of being at least a fixed positive amount. Thus W grows linearly, not exponentially. This establishes a marked height estimate rather than just a count.

## 4. Total variation and the limiting phase-family tail
For j>=0 define x_j=delta_n+j and weights
  w_j(delta_n) = r^(x_j) W(x_j).
The terminal-excess law among actual n-shell survivors has total variation distance o(1) from the discrete probability bank w_j / sum_l w_l, uniformly along the actual phase sequence. Indeed the positive lower bound on the first weight and summable upper bound O((j+1)r^j) follow from W(x)>=1 and the renewal bracket. The true tail is uniformly exponentially tight by the tilted convolution bound in Section 1: for 0<t<t*, the tilted coefficient of exp_*(A) is O_t(n^-3/2), while d_n total is >=||A_n||>=const*n^-3/2. For each finite j range use the uniform local formula, then send that range to infinity. No averaging over delta_n is performed.

The phase bank has a genuine moving heavy tail in the actual height ratio R=3^x. For large R, uniformly in delta in (0,1),
  P_phase(3^x>=R) = Theta(log(R) * R^-beta*).
This follows by summing (j+O(1)) r^j starting at ceil(log_3 R-delta). The log factor is the record renewal correction missing from a geometric overshoot guess. Phase dependence is real: W jumps at x=1-alpha by the one-step record atom of probability alpha. At fractional phase delta=1-alpha only the j=0 weight jumps, not any j>=1, because equality of fractional phases forces the same length k=1 (alpha irrational), and a one-step endpoint is at most 1-alpha. Other atoms may accumulate, but W is locally finite and its one-sided jump is exactly this atom. The normalized bank therefore has different one-sided limits, so it cannot be replaced by a single constant phase law.

## 5. Sharp moment trichotomy on the actual shell
Let M_n(beta) denote the mean of (T_c^n(m)/m)^beta over actual roots surviving n steps in [2^n,2^(n+1)). Put t=beta log 3 and
  G_n(t) = sum_x e^(tx) d_n({x}).
The uniform marked-height comparison gives M_n(beta)=(1+o(1))G_n(t)/G_n(0) for every fixed real beta. The exact finite identity
  G_n(t)=Q(t)^n P_{p_t}(S_1,...,S_n>0),
  Q(t)=(1+e^t)e^(-alpha*t)/lambda, p_t=e^t/(1+e^t)
follows by weighting each ballot word, with S_k counting odd steps minus alpha*k.

* beta<beta*: G_n(t)=Theta_t(n^-3/2) by the tilted convolution bound and the first kernel term, hence M_n(beta)=Theta_t(1) (with the phase-family moment asymptotic if desired).
* beta=beta*: p_t=alpha, Q(t)=1. The centered survival probability is asymptotic to C0/sqrt(n), with positive C0. For completeness, the scalar cycle identity gives its generating function as (1-z)^-1/2 exp(sum_(k>=1) [P_alpha(S_k>0)-1/2] z^k/k). The bracket is O(k^-1/2) by the Bernoulli normal approximation, so the coefficients of the exponent are O(k^-3/2). The exponential has absolutely summable coefficients also O((k+1)^-3/2), by the same largest-index convolution estimate above with absolute values. Convolving with central binomial coefficients of (1-z)^-1/2 gives the stated asymptotic (split bounded k, then tail at n/2). Explicitly C0=pi^-1/2 exp(sum_(k>=1)[P_alpha(S_k>0)-1/2]/k). Consequently M_n(beta*)=Theta(n).
* beta>beta*: p_t>alpha, Q(t)>1. The survival probability converges to a positive limit (positive drift, a finite initial run followed by the positive-drift walk's finite lower infimum). Its exact value is exp(-sum_(k>=1) P_(p_t)(S_k<=0)/k) by the scalar identity and the Abel limit; the sum converges by Chernoff. Thus M_n(beta)=Theta_beta(n^(3/2)Q(t)^n).

The threshold 0.488077... is distinct from the exponent-one rare-upcrossing law on the unconstrained Haar process: here we condition on actual shell survivors at the horizon tied to the seed size. The critical moment grows linearly even though the typical survivor has bounded height ratio. Large moments are driven by a different stratum of actual marked parity words.

## Replay
For genuine finite count recursion no floating threshold is needed: maintain P=3^lo as n increases and double Q=2^n, increment lo until P>Q. The recurrence D_(n,a)=D_(n-1,a)+D_(n-1,a-1) at a>=lo and zero elsewhere computes exact counts. For numerical moment checks use p=alpha instead of unit weights; it is the same finite word count with a different measure. The following values were independently computed through n=2200 (illustrative, floating weights, exact tested ballot cutoffs):
  n=200: n^1.5 G_n(0)=8.91875, M_n(beta*)/n=.07472
  n=800: 10.44576, .06390
  n=1600: 10.75719, .06205
  n=2200: 10.31634, .06468
At n=2200 the first j endpoint scaled centered mass is 3.26104; the renewal approximation truncated through 700 steps is 3.15283. The truncated W deliberately undercounts, and is not used as an exact asymptotic certificate.

```js
let alpha=Math.log(2)/Math.log(3),r=(1-alpha)/alpha,N=2200;
let row=new Float64Array(N+1);row[0]=1;
let Q=1n,P=1n,lo=0;
for(let n=1;n<=N;n++){
 Q*=2n;while(P<=Q){P*=3n;lo++}
 for(let a=n;a>=0;a--)row[a]=a>=lo?(a?alpha*row[a-1]:0)+(1-alpha)*row[a]:0;
 let G=0,S=0;for(let a=lo;a<=n;a++){S+=row[a];G+=r**(a-alpha*n)*row[a]}
 if([200,800,1600,2200].includes(n))console.log(n,n**1.5*G,S/(n*G));
}
```

## Archive connections and next use
- [Odd-table renewal determinant](https://github.com/eliottcassidy2000/math/commit/d491d47d059511eb0458d1e1540b001e5c340e17): reversal converts a marked survival constraint into a record renewal law.
- [Doily one-arrival-bit reset](https://github.com/eliottcassidy2000/math/commit/a27bfebe0546bde3121ad3601059f60f77b42732): the one-step ladder atom produces a visible phase jump rather than disappearing under averaging.
- [Primitive cycle atomic wall jumps](https://github.com/eliottcassidy2000/math/commit/825286cb13829b337525347eb23c7e82dbc6ebf2): retaining the phase as a moving lattice is necessary for a literal limit.
- [Marked residue-height tariff](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard-zero-regiment-marked-residue-capacity-repair.md): the actual terminal excess now has a rigorous renewal bound under finite survival, instead of pretending an integer imposes iid future valuations.

The natural next problem is a coupled two-shell law: the endpoint can be carried into the next stage with its *actual* binary residue and height, not independently sampled from the phase bank. This result does not establish that coupling or universal descent.
