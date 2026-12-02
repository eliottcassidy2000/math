# Binomial tournament probes isolate analytic rank without global GRH

2026-12-02. First scheduled follow-up to the [signed Collatz resonance](../bsd_signed_collatz_tournament_resonance_20261202/README.md) and [fixed-height gain streams](../automorphic_grh_tournament_chern_20261202/README.md). The Abel readout is unconditional but lives on a continuation of the infinite series. This note gives a finite, exponentially convergent statistic under a much smaller, explicit **local** zero exclusion. It does not assert that exclusion for all curves, or identify analytic and algebraic rank. For background on generalized Li coefficients see [Lagarias](https://aif.centre-mersenne.org/articles/10.5802/aif.2311/); for the rank distinction see [Wiles's Clay description](https://www.claymath.org/millennium/birch-and-swinnerton-dyer-conjecture/).

## A finite stencil whose rounding error does not accumulate

Use a modular elliptic curve in unitary normalization at height zero. Let a>1, b=a−1/2, d=2b, and suppose the actual tournament move at entry j has signed half-gain h_j with |h_j−C_j|≤1. Write r for analytic rank and set
\[
 w_\rho=1-\frac{2b}{a-\rho},\qquad
 c_\rho=-\frac{4b^2m_\rho}{(a-\rho)^2},\qquad
 C_{j+1}=\sum_\rho c_\rho w_\rho^j .
\]
Take any real 0<t<1. The rank statistic at degree N is
\[
 R_N(t)=-\frac14\sum_{j=0}^N\binom Nj(1-t)^{N-j}t^j(-1)^j h_{j+1}.
\]
The weights before the alternating signs are a probability distribution. Thus the entire finite stencil amplifies no rounding error: replacing h by C perturbs R_N by at most 1/4, even when individual unrounded terms grow exponentially. The exact unrounded formula from the binomial theorem is
\[
 R_N^{\rm exact}=r-\frac14\sum_{\rho\ne 1/2}c_\rho
 (1-t-tw_\rho)^N.
\]
This is an alternating readout at a binomially distributed time, not an assertion of randomness in a Collatz orbit. On a signed-Collatz clock, each sampled j still needs its parity. The intrinsic positive two-cycle supplies it; a closed odd negative cycle needs the parity double cover from the preceding note.

## Exact disk of potentially growing terms

Put x=Re rho−1/2 and y=Im rho. Direct squaring gives
\[
 |1-t-tw_\rho|^2
 =1-4t\,\frac{(1-t)(x^2+y^2)-bx}{(b-x)^2+y^2}.
\]
In particular, a noncentral term has modulus at least one exactly on the **closed disk**
\[
 (x-L/2)^2+y^2\le (L/2)^2,\qquad L=b/(1-t).
\]
The disk is tangent to the critical line at the central point. If it contains no noncentral zero, q=sup_{\rho\ne1/2}|1-t-tw_\rho| is strictly less than one: all individual values are <1, and as |Im rho| goes to infinity the modulus tends to |1−2t|<1. With B=sum_{\rho\ne1/2}|c_\rho| we obtain
\[
 |R_N(t)-r|\le \tfrac14+\tfrac14 B q^N.
\]
Consequently B q^N<1 suffices for nearest-integer recovery. If the root number is supplied, the functional equation fixes r modulo two; choosing the nearest integer of that parity only requires B q^N<3. The statement is effective given certified bounds for B,q; q can be bounded from a list enclosing every zero to some height, using the formula or |(1-t-tw_\rho)-(1-2t)|≤2bt/|y| for the remainder. The zero exclusions and bounds are extra inputs, not outputs of the integer stream. Numerical cancellation may require large exact integers; with rational t and exact gains the stencil itself can be evaluated exactly.

A bound on B not requiring a list is B≤4b² g(a)/(a−1) for g=F'/F. Indeed for this real self-dual F, Hadamard's factorization in the centered variable supplies
\[
 g(a)=\sum_\rho m_\rho \operatorname{Re}\frac1{a-\rho}.
\]
To see this, factor out the central order and pair the remaining zeros at opposite offsets δ=ρ−1/2 and −δ. The paired factors are 1−(s−1/2)^2/δ² and converge locally by the order-one zero bound. Hadamard permits a residual exponential linear in s−1/2; functional-equation parity forces the linear coefficient to vanish. At real a the expression is real; its real-part sum converges absolutely since the real parts of the zeros lie in [0,1]. Now Re(1/(a−ρ))=(a−Re rho)/|a−ρ|²≥(a−1)/|a−ρ|².

### How local?

* At the original a=2 with t=1/2, no off-line zeros at |y|≤sqrt(5)/2 is sufficient: the zero strip gives 0<x≤1/2 and x(3−x)≤5/4. Even inside that height window most points are irrelevant; the disk is the exact test.
* With a=17/16 and t=1/16 the dangerous disk has radius 3/10. Noncentral critical-line zeros never interfere, and off-line zeros above 3/10 cannot interfere. By letting a decrease to 1 and t decrease to zero the radius decreases toward 1/4. For every η>1/4 one can therefore choose fixed a,t such that certifying no offending low zeros up to η suffices. These are not claims that zeros in such disks exist or that one must prove an exclusion all the way to height η.
* Under GRH one may take t=1/2, which minimizes the modulus of every individual critical-line noncentral mode among all t in (0,1). If the least positive absolute noncentral ordinate is γ*, then q=b/sqrt(b²+γ*²). The earlier alternating Cesàro statistic has a 1/N bound; the binomial stencil gives an exponential bound with the same worst-case rounding budget.

This improvement over GRH is literal: off-line modes can grow in the original gain stream while decaying exponentially in the finite stencil. The full stream still detects interior poles. We have separated the boundary rank measurement from most of the exceptional spectrum.

## What the stencil cannot do

Any probability stencil with the same central sign has multiplier sum_j p_j(-w)^j. For a real mode w<-1 this is ≥1, and tends to infinity if its sampling times escape every finite range. Such a mode is precisely a real zero with ρ>1/2 in the strip. Thus mere averaging with nonnegative probabilities and alternating signs cannot suppress that particular obstruction, no matter how the signed Collatz clock schedules visits. A different mechanism, for example certified subtraction or a carefully noise-controlled signed stencil, would be required. The claimed 1/4 limiting radius is only within the given binomial family, not a general optimality theorem for all stencils.

The statistic uses independently compiled moves, not a joint rule for a sequence of boards. It does not fix an absolute path count, nor compare the analytic readout with independent rational-point certificates beyond the distinction above. In particular it does not prove Chan–Pak or BSD.

Replay: node replay.js checks the disk inequality exactly on a lattice of test points and tests exact finite rank recovery in a synthetic symmetric spectrum with off-line growth, conjugate and reflected modes, and bounded rounding.
