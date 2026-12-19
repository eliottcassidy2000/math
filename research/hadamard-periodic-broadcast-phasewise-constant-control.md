# Periodic binary broadcast needs no control period longer than the channel period

The [homogeneous trace proof](https://github.com/eliottcassidy2000/abstract-structures/blob/80141e7652ef15616f7ae589f1b1a819253105c6/concepts/exact-vs-noisy-traces/signed-binary-broadcast-exact-worst-history-rate.md) and [spine control proof](./hadamard-broadcast-both-signs-jensen-control.md) extend to genuinely periodic channels. Let K_1,…,K_p be positive binary kernels with nonzero determinants, repeated in order; their determinants may have different signs. At phase j permit a log side field e in one fixed compact interval I_j. **The optimal exponential rate in this control model is attained by repeating a single p-vector of fields.** In particular neither alternating across blocks of the p-cycle nor a long nonperiodic policy can improve the limiting rate. The field need not be the same at distinct phases.

## Scalar-field trace averaging across complete periods

In ascending spine order, use the positive normalized transfer
```
T_j(e) = diag(exp(−e/2),exp(e/2)) K_j^T / sqrt(|det K_j|).
```
It realizes x↦e+φ_j(x) on log odds and has determinant ±1 independent of the control. For an Np-step field word, the trace of the product is a sum of positive constants times exponentials of linear forms in the controls (expand along closed two-state paths). It is therefore convex in the whole field vector.

Cyclically shifting the word through multiples of p preserves its trace: it rotates the list of transfer matrices without changing any phase assignments. Average all N rotations. The resulting word repeats the phasewise arithmetic means of the log side fields, and these means remain in the respective intervals. Jensen says its trace is no greater than that of the original word.

For a positive two-by-two product of determinant ±1, the Perron eigenvalue is a strictly increasing function of trace at a fixed determinant sign. The same sign applies to both compared words. On the periodic orbit of a transfer word, the absolute projective return multiplier is the inverse square of its Perron eigenvalue (the other eigenvalue is the determinant divided by the Perron eigenvalue). Thus the phasewise-averaged word is at least as good as the original repeated word. Optimizing only over I_1×⋯×I_p now gives the optimal per-step rate
```
minimize Perron(T_p(e_p) ··· T_1(e_1)) over the p intervals;
then raise that minimum to the power −2/p.
```
Equivalently one can minimize trace of the single p-block, because its determinant sign is fixed.

## Why this covers arbitrary schedules

Each spine map is uniformly contractive in log odds, with constant at most max_j c(K_j)<1. For any finite word, after a bounded initial segment, comparing the actual orbit to the fixed point of the repeated word costs only O(1) in total log derivative: the initial discrepancy decays geometrically and the log derivative is uniformly Lipschitz. Round the length down to a whole number of periods; the omitted bounded number of steps changes only the prefactor. This proves the same rate upper bound for nonperiodic schedules. The repeated p-vector attains it.

If phasewise side intervals describe the physical limiting fields and each chosen control can be approximated in the disjoint side subtrees with errors tending to zero, the same rate applies to actual worst histories. Without that realization input, the theorem remains valid as a control upper bound. It does not say that the optimizing histories are likely or cheap to produce.
