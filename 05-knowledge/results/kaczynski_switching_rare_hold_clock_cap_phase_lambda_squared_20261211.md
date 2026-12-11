# The sharp high-order clock-cap threshold is lambda²/4

2026-12-11. [Hadamard's exact lattice-facet criterion](hadamard_switching_positive_clock_minimal_cap_20261211.md) determines the minimum cap for every moment packet. In the parity-conditioned Poisson limit it has a simple high-order phase: for Poisson mean lambda and degree d, the absolute smallest cap L=d becomes feasible at

    d = (1/4+o(1)) lambda²    as lambda -> infinity

in either parity. More precisely, for every fixed delta>0, all d>=(1+delta)lambda²/4 are feasible for large lambda, whereas all positive d<=(1-delta)lambda²/4 are infeasible. For a binomial hold law of bounded mean, L=d is feasible uniformly once d is sufficiently large and J has mass at or above d. Thus the minimum cap eventually grows exactly one slot per extra degree at fixed mean.

## Unique candidate at cap d

Let p_j=Pr(J=j), with J=(H-e)/2 conditioned on parity e of H. Matching moments through degree d on {0,...,d} has a unique solution, by Vandermonde, given by binomial inversion of the factorial moments. If w_j is its jth weight, the elementary partial alternating binomial sum gives

    w_j = p_j + (-1)^(d-j) sum_(r>=d-j+1)
                            p_(j+r) C(j+r,j) C(r-1,d-j).    (1)

Indeed for a point with m> d the coefficient in this inversion is
C(m,j) sum_(i=0)^(d-j) (-1)^i C(m-j,i)
= (-1)^(d-j) C(m,j) C(m-j-1,d-j).
For m<=d the coefficient is 1 at m=j and zero otherwise. Only j with d-j odd can fail positivity. Cap below d is impossible by the nonnegative falling factorial test.

For a parity-conditioned Poisson law the exact ratio is

    C(j+r,j) p_(j+r)/p_j
      = lambda^(2r) / [r! product_(l=1)^r (4j+4l+4e-2)].

For binomial H~Bin(k,q) this is an upper bound with lambda replaced by mu=kq/(1-q); the missing finite-population factors are <=1. This handles any j with p_j>0, and when the distribution has mass at or above d every coordinate 0 through d in that parity is positive.

## Match the upper and lower thresholds

Write t=d-j. When j is at least (1+delta/2)lambda²/4 the correction divided by p_j is bounded by

    S_t(v) = sum_(r>=t+1) C(r-1,t) v^r/r!
           = (1/t!) integral_0^v u^t exp(u) du,
    v=lambda²/(4j+2)<1.

For odd t>=1, S_t(v)<=S_1(v)=(v-1)e^v+1<1. When j is smaller, t is at least delta lambda²/8. Bounding C(r-1,t)<=2^r and 4j+4l+4e-2>=2l instead gives the tail sum of lambda^(2r)/(r!)², starting at r>=t+1; that tends to zero. This proves feasibility above the threshold. The same argument gives eventual feasibility with bounded mu, by splitting j at a fixed bound larger than mu² and then sending d to infinity.

For necessity take j=d-1 (t=1). With d<=(1-delta)lambda²/4, every factor lambda²/(4j+4l+4e-2) for finitely many fixed l is eventually at least 1+delta/2, uniformly in d in that range. Since S_1(1+delta/2)>1, a finite initial segment of the positive sum already exceeds 1. The j=d-1 weight is negative. This proves the sharp asymptotic coefficient 1/4.

As illustrations, numerical evaluation of (1) at Poisson means 4,8,12,20 gave smallest feasible degrees 4,16,36,100 in even parity and 3,15,35,99 in odd parity. The argument only asserts the asymptotic threshold, not an exact formula at moderate means. This is the physical offset cap; the accompanying likelihood estimate is a separate input.

Archive prompts: [binary factorial port truncation](https://github.com/eliottcassidy2000/math/blob/b30ea1c65f02d2886b4d32134631d39c5a493553/05-knowledge/results/tournament_signed_open_ports_binary_factorial_truncation_20261210.md) suggested using exact binomial signs before bounding the tail; [resonant marked Poisson clocks](https://github.com/eliottcassidy2000/math/blob/39b8cc85bf5d90f097d6d2be45ac675c93d9b8ff/05-knowledge/results/heraclitus_erdos25_resonant_affine_slopes_marked_poisson_20261211.md) suggested separating the conditional law at each mark; [anchored Mellin projection](https://github.com/eliottcassidy2000/math/blob/3a7932856ad19d087eb4ce7fe8f0d7d94e421c34/05-knowledge/results/anchored_wheel_single_projection_sharp_cutoff_exponent_20261210.md) suggested that a single carefully retained boundary coefficient should detect the threshold.
