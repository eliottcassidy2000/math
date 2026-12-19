# Row activation in the projective cusp: no holes and a logarithmic onset

[Global compactness](https://github.com/eliottcassidy2000/math/blob/5daf9d8fd0e182d888b9656ccb64092ac10459a7/research/absolute-shtuka-projective-global-compactness-cusp-reduction.md) leaves the finite-strip mass problem. In [the centered saturated interval model](https://github.com/eliottcassidy2000/math/blob/5f7eb6d033ba46c33fa2747c30c34fec5ff134ce/research/absolute-shtuka-projective-fixed-strip-two-row-optimum.md), two exact properties constrain every minimizing row profile:

1. In a strip allowing all heights from 1 through H, the occupied heights are an initial segment. The **slope widths**, not the masses, strictly decrease on that segment.
2. A missing row whose first variation is zero is *not* stable. The first nonzero term on giving it mass t is t² log t+O(t²). Thus an optimum must have a **strict** first-order margin against every allowed missing row.

## Common edge potential

Put c_j=φ(j), m_j=c_j a_j and use a_j for the full interval width. Let f=Σ_j c_j 1_[−a_j/2,a_j/2] be the combined slope density and U(x)=∫ log|x−y| f(y)dy. This even continuous function strictly increases on the positive half-line: for a single interval of half-width A>0 its potential derivative away from x=A is c log((x+A)/|x−A|)>0; the singularity at A is integrable. The derivative of the strip cost with respect to m_j, holding all other masses fixed, is
`
d_j = 2 log j + 2 U(a_j/2).
`
This includes the one-sided derivative at zero, d_j=2 log j+2U(0). To see the formula, change the saturated row by adding half of the increment at each of its two moving endpoints. Symmetry gives the same U at each end.

At a minimum all positive rows have the same derivative λ; any allowed vacant row i has d_i≥λ. If i<j and j is occupied, then a_i=0 would give d_i<d_j, impossible. If i<j are both occupied, their common derivative and strict monotonicity of U give a_i>a_j. This reduces the candidate faces of the entire H-dimensional simplex to at most H initial segments; it does not assert convexity or uniqueness on any one face.

## Activation at a tied edge

Move mass t from one occupied row r to an empty row j. Existing-row contributions have Taylor remainder O(t²): the interval antiderivative in the pair formula is twice continuously differentiable except for a logarithm in its second derivative at zero. For two *different* existing rows the widths are strictly distinct, so no such singular argument arises; existing self terms use the smooth positive-width formula. A new/old pair contributes a linear term plus O(t²) because the short new interval samples a smooth potential near the center of each positive-width old interval. The new row itself contributes precisely t²(log(t/c_j)−3/2). Hence the exchange costs (d_j−λ)t+t² log t+O(t²). At equality it strictly lowers energy for small positive t. In particular, the single-row optimizer has d₂=d₁ (the interval endpoint potential exceeds its midpoint by log 2), so row 2 improves it even though the linear test is inconclusive.

For bounded-strip minimization the cheapest unused derivative, if one exists, is therefore exactly the first missing height. An infinite finite-support optimizer would need this first unused height to have a strictly positive derivative gap even when all rows are allowed. This does not yet rule out such an optimum or prove the half-disk constant.

## Numerical reconnaissance, not lower certificates

Projected descent with four deterministic starts gives the following feasible energies. These are upper bounds on the corresponding strip minima, not certified optima. They approach the half-disk value −1.64702958338 from above in this run. The widths at the computed profiles decreased strictly whenever all rows were occupied.

```
height     feasible energy
  1        -1.500000000000
  2        -1.587208023961
  3        -1.616621114398
  4        -1.624763021734
  5        -1.634761569006
  6        -1.636877193143
  8        -1.640685743774
 10        -1.642768465800
 15        -1.645450660899
 20        -1.645989884508
 30        -1.646319628541
 42        -1.646676841354
```

The row count 42 is a test size, not a cutoff. This first-variation calculation is the finite-strip counterpart of the occupied-shell versus edge-charge distinction in the [chorded Young/Gauss wedge](./fermat-chorded-young-staircase-gauss-hamilton-decoder-and-circular-collatz-wedge.md); neither supplies a Collatz implication or a shtuka construction.
