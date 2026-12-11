# A finite test for which periodic Rule 30 time clocks share rare events

The [zero/one bivariate law](https://github.com/eliottcassidy2000/math/commit/ab43325cb08781fca57cd32fc7239926bc3fee2d) is one instance of a general local classification. Fix two periodic binary sequences U,V, including their time phases. Let C_w^V(r) prescribe B_t(r)=V(t) for t=0,...,w−1, and similarly for U. Each event has probability 2^(−w) by left-permutive triangular pivots.

For a fixed even lag s=2j, read back from the right boundary:

    F_0(t)=V(t),   F_1(t)=a(t),
    F_(i+2)(t)=F_i(t+1) XOR (F_(i+1)(t) OR F_i(t)).

The exact criterion is whether F_(2j)(t) is identically U(t) for every possible a, at every time phase. This is a finite truth-table test: take phases modulo a common period of U,V and vary only a(t),...,a(t+j−1). Dependence on V can extend one sample further to t+j.

* If the criterion holds, Pr(C_w^U(r) | C_w^V(r+2j)) is exactly 2^(−j) for w>=j.
* Otherwise the conditional probability decays exponentially in w, with constants depending on the two words and lag.
* For every odd lag the joint probability is exactly 4^(−w), since opposite-parity ordered pivots are disjoint.

**Proof.** Conditional on the right-hand event, the penultimate word a(t)=B_t(r+2j−1), 0<=t<w, is independent fair. Its pivots and those of the prescribed right column are distinct, and combined the linear-in-the-pivot equations are triangular. For t<=w−1−j the backward rule uses only available samples, and a proposed left event requires F_(2j)(t)=U(t). If a phase has a failing a-word, take independent disjoint sample blocks at that phase to obtain exponential decay. If every phase is forced to match, the first w−j equations of the left event are automatic. The last j left-column pivots lie strictly left of the entire right event's input cone, and hence retain independent fair tests in descending pivot order. This proves exactness. Irrespective of the criterion, these same fresh pivots give the upper bound 2^(−j) when j<w.

In particular with V all zero, the backward impulse a=(1,0,0,...) and the all-zero a give different F_s for every s>=1. With V all one, F_2 is identically zero. For s>=3, the all-zero a gives zero, whereas the impulse gives F_i equal to the impulse for every i>=3 (on the one-sided time interval beginning at the impulse); hence there are no other forced lags for constant clocks. This recovers the exceptional half-intensity directly from arithmetic of the two columns.

**Consequence for counts.** In a window with n2^(−w)->lambda, the limiting cross covariance of distinct clock types is lambda times the sum of 2^(−j) over forced lags, counting each direction separately. Same-site distinct types eventually exclude each other and do not contribute in the limit. This follows by writing the covariance as a lag sum: odd and disjoint lags contribute zero, fixed even lags use the dichotomy, and the fresh-pivot envelope is summable. For a single clock type with no forced self lag, the same dominated-convergence argument in the local-dependence Poisson bound yields its Poisson law. A bank with no pairwise forced lags, including self lags, similarly has independent Poisson limits. This statement does not assume a general cluster law in the presence of multiple simultaneous forced lags.
