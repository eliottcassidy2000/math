# The optimal binary observer over many nine-clock returns

The [finite-product loss](https://github.com/eliottcassidy2000/math/blob/0cf3f058fee3b563ad6c6928f419df490963e04b/research/paley-nine-return-one-bit-fails-under-products.md) identifies when one named bit stops keeping the full gap. Here is the exact asymptotic cost of restricting every independent return to one bit, **even with feedback**.

The hidden-duration return law P versus the uniform law Q, grouped by identity, transposition, and 3-cycle, is
```
P=(1/4,1/2,1/4),     Q=(1/6,1/2,1/3).
```
Each group has constant likelihood ratio, respectively 3/2, 1, 3/4, by the [signed return computation](https://github.com/eliottcassidy2000/math/blob/01b9ef31afbbdaa0de80c80412948b2e0a6204b9/research/heraclitus_nine_clock_timing_privacy_and_ramanujan_cusp_scale_20261215.md). Let n independent returns be drawn from one of the two laws with equal prior probability. Before each new draw the observer may choose any binary read of that draw, depending on previous bits and independent randomization. It may not retain the raw permutation or combine two raw returns into a single query. Then the exact best equal-prior error exponent is
```
−log min_(0≤s≤1) [(1/4)^s(1/6)^(1−s) + (3/4)^s(5/6)^(1−s)]
  ≈ 0.005323894816.
```
The same fixed bit, “is it the identity?”, attains the rate. The full-permutation exponent is ≈0.007227464742; repeating the named-pair survival bit alone gives ≈0.003719554942. This is a long-run decision rate, not an exact finite-n statement about total variation or a claim about shared rather than independent returns.

## Uniformly best binary channel at every interpolation parameter

Write (p,q) for the success probabilities of one binary read under P and Q. For s strictly between zero and one the interpolation coefficient is C_s(p,q)=p^s q^(1−s)+(1−p)^s(1−q)^(1−s). With q fixed, this function is concave in p, so only the extreme feasible p values matter. These extremes fill observations by likelihood ratio, in decreasing or increasing order, allowing a fractional last atom (intermediate randomization). The coefficient is jointly concave on each linear segment of that frontier. Its minimum is therefore at a likelihood-group boundary. Apart from trivial constant reads and complements, the only candidates are identity versus rest, or 3-cycles versus rest.

Both candidates have p=1/4 and q=1/6 or 1/3. Put f(q)=C_s(1/4,q). Then f'(1/4)=0 and f'''(q)>0 for 1/6≤q≤1/3: its sign is the sign of (1/4)^s q^(−2−s)−(3/4)^s(1−q)^(−2−s), positive since (1−q)/q≥2>3^(s/(s+2)). The curvature f'' is therefore strictly more negative left of 1/4 than at the reflected points to its right. Integrating twice shows f(1/6)<f(1/3). Thus identity is optimal at *every* s, not just at the minimizing parameter. Strict Hölder within the mixed-likelihood “not identity” group gives the strict full-data advantage.

## Why feedback cannot regain the exponent

Fix any adaptive strategy. Conditional on the transcript before read i, write P_i,Q_i for its two output laws; they have common support and likelihood ratios bounded by 3/4 and 3/2. Choose s_i in [0,1] minimizing C_i=Σ P_i^s_i Q_i^(1−s_i), and define a third conditional law R_i proportional to P_i^s_i Q_i^(1−s_i). If P_i≠Q_i the minimizer is interior and its derivative vanishes, so E_R log(P_i/Q_i)=0 conditionally on the transcript. If P_i=Q_i this is automatic.

Along a path under R, the two log density ratios of the path laws P and Q to R are respectively
```
Σ log C_i + Σ (1−s_i)log(P_i/Q_i),
Σ log C_i − Σ s_i log(P_i/Q_i).
```
The latter sums are bounded-increment martingales because s_i is chosen from the past. By the usual exponential martingale bound, with R-probability 1−o(1) both are at least −n^(2/3). For every history C_i≥C*, the optimum identity coefficient minimized over s. Therefore the equal-prior error, half the integral of the smaller path density, is at least (1−o(1)) (C*)^n exp(−n^(2/3))/2 uniformly over all policies. Independent private randomness can be conditioned on; the bound is uniform in its realization. Repeating the identity test gives the matching upper bound (C*)^n/2 by bounding the smaller density by the geometric interpolation. This same tilt argument gives the full exponent using three outputs.

The threshold does not compete with the [tree-sampler degree tests](https://github.com/eliottcassidy2000/math/blob/b64f0d4bccacf11acf687f6e319fee1634e0ba16/research/returned-tree-optimal-degree-observer-error-exponents.md): those compare different tree laws even at fixed cycle; here the underlying law is one independent clean return, and the restriction is one bit per return rather than one bit after jointly reading a batch.
