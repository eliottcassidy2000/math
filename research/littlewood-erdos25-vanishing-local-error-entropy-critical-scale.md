# Erdős #25: every vanishing density-gauge error is globally harmless

Read Chojecki's primary [Truncated Congruence Sieves and Erdős Problem 25](https://www.ulam.ai/research/erdos25.pdf), §§4–6. The exact target is existence of logarithmic density of the original delayed survivor, not necessarily natural density. This note weakens the sufficient quotient-sieve harmonic estimate, and repairs a minor power-of-log estimate in the printed proof, without solving the remaining tower charge.

Let n_i be distinct increasing positive moduli with representatives 0<=a_i<n_i. The first-kill sets are disjoint and of the form

    E_i={a_i+n_i t : t>=1, t∈S_i},

with periodic quotient S_i of density d_i=n_i e_i, e_i=mu(E_i), 0<=d_i<=1, sum e_i<=1. The original activation is used: since n_i>n_j for previous rows, every earlier row is already active at a point of E_i.

## 1. A general vanishing-gauge criterion

Write U(X)=sum_(n_i<=X)1/n_i <= log X+O(1). For any bounded nonnegative f on [0,1] with f(0)=0 and f(d)->0 as d down to zero,

    sum_(n_i<=X) f(d_i)/n_i = o(log X).

Proof: for any eta>0, the total reciprocal weight of rows d_i>=eta is at most (1/eta) sum e_i<=1/eta. The remaining weighted sum is at most U(X) sup_(0<=d<=eta) f(d). Divide by log X, then let eta decrease to zero. No assumptions on independence, period sizes, or row ordering beyond the original distinctness. For nonnegative concave nondecreasing f, Jensen additionally gives the sharp ledger bound U f(1/U) for U>=1.

Consequently **a one-sided local estimate** suffices:

    sum_(1<=t<=Y,t∈S_i) 1/(t+a_i/n_i)
      <= d_i log Y + C f(d_i) + tau_i,

for all Y>=1, with a single vanishing f, C uniform, tau_i>=0 and sum_(n_i<=X) tau_i/n_i=o(log X). This proves the logarithmic density equals delta=lim delta_i: multiply the local estimate by 1/n_i and sum. For n_i>X/2 the total contribution is O(1) by distinct moduli, and for n_i<=X/2 replacing Y=(X-a_i)/n_i by X/n_i changes the main term by O(sum e_i). The main term sum e_i log(X/n_i), divided by log X, tends to 1-delta by integrating the monotone prefix density. Thus the limsup removed logarithmic mass is at most 1-delta. The opposite bound is already supplied by every finite prefix; no lower local estimate is required.

This allows substantially larger local error than d log(2/d), or any fixed entropy power: even 1/log log(e^e/d) is harmless, with f(0)=0.

## 2. Precise critical modulus-dependent scale

Suppose the local error term is d_i^alpha_i, 0<alpha_i<=1. If alpha_i log log n_i -> infinity, then

    sum_(n_i<=X) d_i^alpha_i / n_i = o(log X).

For fixed 0<theta<1, n_i<=X^theta costs at most theta log X+O(1). On X^theta<n_i<=X, alpha_i >= A(X)/loglog X where A(X)->infinity (cap the common exponent by 1). By Hölder, for common exponent alpha in (0,1], sum d_i^alpha/n_i <= (sum e_i)^alpha U^(1-alpha) <= U^(1-alpha). Divide by log X: this tends to zero on the large moduli range because alpha loglog X -> infinity. Then theta down to zero proves the claim.

The scale cannot be improved for arbitrary ledgers with only sum e_i<=1. Take every integer n>=16, d_n=c/[log n (loglog n)^2] with c>0 small enough that sum d_n/n<=1. At alpha_n=A/loglog n for any fixed A>0 (cap by 1), d_n^alpha_n -> exp(-A), so the normalized weighted error sum tends to exp(-A), not zero. This is an abstract sharpness example, not an assertion that these exact numbers are realizable first-kill densities.

For the entropy-power detail in §5 of Chojecki's paper, there is no general pointwise comparison between d log^2(2/d) and d log(2/d). But the squared term is harmless directly by part 1. Quantitatively for any fixed q>0,
    
    sum e_i log^q(1/d_i) = O_q((1+log^+ U)^q).

Indeed the e-weighted tail at level t is <=min(1,U exp(-t)). Integrate q t^(q-1) times this tail. It also yields sublogarithmic total even for q growing up to (1-epsilon) loglog X/logloglog X: above T=log(2+log X), which bounds log U from above, use t^(q-1)<=T^(q-1)exp((q-1)(t-T)/T), with q/T=o(1), so the tail contributes O(q T^(q-1)). This corrects the power estimate without changing the conditional theorem.

## 3. The local charge need only track the first period

Let M_i be any period of S_i, K_i=d_i M_i its integer number of occupied residues, and s_i the least positive occupied representative (empty sets contribute zero). Put

    R_i=max(0, sup_(1<=Y<=M_i) [sum_(t<=Y,t∈S_i)1/(t+a_i/n_i)-d_i log Y]).

For every Y>=1 the positive harmonic excess is <= R_i + C d_i. Indeed after the first period, every complete block jM_i<t<=(j+1)M_i contributes at most K_i/(jM_i)=d_i/j; subtracting d_i log((j+1)/j) leaves O(d_i/j²). The last incomplete block contributes at most d_i. The global excess is therefore controlled by the named first-period transient only. A simple bound is R_i <= 1/s_i+log(1+K_i/s_i), obtained by placing the K_i distinct occupied residues as early as allowed. The valuable point is the actual first-period profile rather than the exponentially large formal lcm alone.

For example, if outside a set of rows with logarithmically negligible weighted transient, the quantities K_i/s_i are bounded by a common vanishing gauge in d_i, the criterion proves logarithmic density. The first-hit tower has K_i=1,s_i=1,d_i tiny; it refuses this gauge, so the key obstruction has not been waved away.

## Three past-session mechanisms

- [Dyadic near-Fermat outer-band harmonic entropy](https://github.com/eliottcassidy2000/math/blob/db92472a377e305de026032969cf6e3ffcf4fccb/05-knowledge/results/hardy_dyadic_outer_band_slope_entropy_and_tv_20261211.md) explicitly separates harmonic-address tails and entropy; here disjoint first-kill masses give an exponential information tail at log(1/d_i).
- [Logarithmic Hausdorff gauge for equal gaps](https://github.com/eliottcassidy2000/math/blob/db92472a377e305de026032969cf6e3ffcf4fccb/05-knowledge/results/heat-infinite-equal-gap-logarithmic-hausdorff-gauge.md) motivates tracking slowly varying gauges at the critical logarithmic scale rather than a single power cutoff.
- [Critical-index Thorin weight entropy](https://github.com/eliottcassidy2000/math/blob/db92472a377e305de026032969cf6e3ffcf4fccb/05-knowledge/results/hadamard_two_restart_probes_thorin_heavy_tail_entropy_20261212.md) illustrates why near-critical exponents need uniform domination; here alpha_i loglog n_i is precisely the criterion for arbitrary first-kill ledgers.

The local harmonic/covering charge is still the work: the preceding criterion does not prove an adequate vanishing bound on the actual arbitrary quotient sieves. It is a broader sufficient reduction for the original problem, not a global resolution.
