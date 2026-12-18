# Independent prime shifts shrink the maximum Pell gap to near the counting scale

Use the fixed-r joint Haar law in the [fourth-moment Pell clock](https://github.com/eliottcassidy2000/math/blob/f6b67fce6ef7598758bc1aa546c07e5780efc238/research/square-sum-many-prime-offsets-fourth-moment-gap-bound.md). In that law the maximum cyclic gap Delta, divided by the log-period, satisfies
```
Delta = O(r (log r)^6 / 2^r) with probability 1−O(1/log r).
```
First take the prime cutoff to infinity for each fixed r (as in the [Hecke phase argument](https://github.com/eliottcassidy2000/math/blob/68b88ebc504e7328ab3f78e8b1446e05c49c2983/research/square-sum-prime-offset-first-bridge-hecke-phase-distribution.md)), then let r grow. This is a high-probability statement, not an improved expectation or a simultaneous growing-r prime theorem.

## Iterate the missing set rather than treating the labels as independent

Normalize the period to one. Up to a common translation the fixed-baseline-sign part of the full bank contains the subset sums of r independent Haar shifts on the circle: if the variables are theta_i, the shift is 2theta_i, still Haar. Use m=r−k shifts initially, where k=ceil(log_2(4r)). For an interval of length delta, let U be the set of its starting positions for which it misses the current bank, and u its Lebesgue measure. When adding one more independent Haar shift Z the new bank is the old bank union its translate, so the new missing set is U intersect (U+Z). **Conditionally on the old bank, its measure has mean exactly u²**, by Fubini.

For the initial m shifts keep the sign forms with first coordinate fixed, as in the fourth-moment argument. The M=2^(m−1) candidate phases are pairwise independent. For each fixed start the count has mean M delta and variance at most M delta, so the empty probability is at most 1/(M delta). The full bank has no more misses than this subbank, hence E u_initial≤1/(M delta). This does not depend on the common translation used to pass from signed sums to subset sums, since the measure of missed starts is translation invariant.

Take delta=r(log r)^6/2^r and K=(log r)^2. For sufficiently large r, M delta is bounded below by a constant times (log r)^6. By Markov, except on an event O(1/(log r)^3), u_initial≤(log r)^−3. At each of the k remaining steps apply conditional Markov to the squaring identity. Except on a combined event of probability at most k/K=O(1/log r), every step satisfies u_next≤K u². The scaled variable K u therefore squares at least as fast toward zero as repeated squaring of its initial upper bound 1/log r. Since 2^k≥4r, the final missing measure is below delta for all large r.

If an actual gap exceeds 2delta, an interval of length delta can start anywhere in an arc of length greater than delta and still fit within that gap; thus u>delta. This contradiction proves the stated bound. Conversely a bank of at most 2^(r+1) phases has Delta≥2^(-r-1) deterministically, so the high-probability bound is within a polynomial factor of the smallest possible maximum gap.

## Structural transfer

The shift adds a *translated copy of the entire old bank*. Its hole set is a marked intersection, not an independent table of 2^r individual observations. Keeping the old holes before taking the next translation gives an exact conditional square. That is the same organize-the-composition-first move as the [marked node-to-edge returns](https://github.com/eliottcassidy2000/math/blob/541848c8a3bb7146b3553c77f1c0120ae2d3ea9a/research/henriksson-square-bracket-reflection-marked-edge-traces.md). Neither the prime-independent theorem for fixed r nor the synthetic Haar argument supplies a Gilbreath or Dirichlet-GRH proof.
