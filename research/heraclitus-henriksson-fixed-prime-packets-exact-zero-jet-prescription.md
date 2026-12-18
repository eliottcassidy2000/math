# Fixed prime packets can prescribe exact Selberg-model zero jets

This extends the [signed-packet approximation and zero clusters](https://github.com/eliottcassidy2000/math/blob/ce32def2470f6c816739ee5d3ca70d6b1e07170c/research/riemann-selberg-signed-packets-zero-patterns-and-constants.md) based on [Henriksson v1, §§2–5](https://hexagonmath.org/pdf/2612.03876v1). It is conditional on that analytic construction and its ordinary Selberg axioms, not an independent Lean verification or a Dirichlet, Dedekind, or automorphic GRH result.

**Exact jet statement.** Fix distinct rescaled locations w_j, a finite list of orders at each, and prescribed real/conjugation-compatible Taylor data. At all sufficiently large N one can tune finitely many real prime-packet coefficients so that
```
G_N(w) = F_N(9/16 + w/log N) / ζ(25(9/16 + w/log N))
```
takes exactly the prescribed jets at all locations. In particular, prescribe zero derivatives through order m−1 and a nonzero derivative of order m to obtain an **exact zero of multiplicity m**, including at any specified conjugate pair of nonreal rescaled locations. This is stronger than a cluster whose zeros may split. The prescribed positions are exact on the w-scale, not fixed far apart in the original complex plane as N grows.

## 1. Use a fixed bank instead of rounding a changing packet count

Let σ*=9/16 and take distinct rational packet scales b_i in (16,19). For coefficients c_i in a bounded box, choose fixed packet sizes M_i=ceil(C N^(σ*b_i)) with C greater than all |c_i| in that box. The original prime occupancy provides those distinct primes in each window. Put
```
t_p = −c_i N^(σ*b_i) / M_i   on packet i .
```
These are continuous in c and inside [−1,1], the entire real parameter range allowed by Henriksson's polynomial. All bank supports are independent of c. The repair norm of the input is uniformly O(N^(−3/5)); below N^25 two packet primes still cannot multiply into the region, so the same coefficient support argument applies, now with the general linear coefficient t_p instead of ±1. In particular the main sum for each packet is −c_i exp(−b_i w), with the original positional error and no floor error on c. All preceding packet error estimates are uniform on the bounded box.

The fixed point for the repair is continuous in c: the contraction is uniform, it maps a common ball to itself, and its formula uses the continuous product map in the coefficient Banach algebra. Explicitly, subtract two fixed-point equations and absorb the term with the uniform Lipschitz factor <1. The coefficient-to-function formula in the truncated Mellin region is also continuous, since the integrating test has bounded weighted dual norm there. Thus on each fixed compact w-set, and a neighborhood of it,
```
G_N(w;c) = 1 − Σ_i c_i exp(−b_i w) + O(N^(−5/2)),
```
uniformly in c. The zeta factor is nonzero on this window. Cauchy's formula gives the same order for every fixed finite jet at the specified locations (with constants depending on those locations and orders); continuity of the jets follows from the same contour formula.

## 2. Select independent scales; correct every jet simultaneously

Keep real target locations and one point from each nonreal conjugate pair. For every order k use as real linear readouts the real derivative at a real point or the pair of real and imaginary derivatives at a nonreal point. Let D be the number of real conditions. As functions of b on (16,19), the resulting rows of the model matrix are linearly independent: after replacing real and imaginary parts by the equivalent conjugate pair of exponentials, a relation would be a sum of polynomials in b times exp(−b w_j) for distinct w_j. These are independent. To see this, apply products of (∂_b+w_l) raised beyond the polynomial degree at each other exponent l; this kills the other terms and is invertible on the polynomial part at the chosen exponent. Hence each polynomial was zero. Using continuous evaluations, the column vectors span R^D on the open interval; rational values already span by density. Choose D distinct rational scales giving an invertible matrix L.

Let β be the prescribed real jet vector and β₀ the vector for the constant 1. For the model solve β₀+Lc*=β. On a fixed closed ball around c*, the actual jet map has the form β₀+Lc+e_N(c) with ∥e_N∥=O(N^(−5/2)) uniformly. The map c↦c*−L⁻¹e_N(c) carries that ball to itself for sufficiently large N. It is continuous, so Brouwer gives a fixed point c_N. Its jet data equal β **exactly**; indeed c_N−c*=O(N^(−5/2)). To force exact multiplicity include a prescribed nonzero next derivative among the conditions. Real coefficients automatically give the companion conjugate jet.

The exact correction depends on retaining both the **scale mark** b_i and the continuous real amplitude t_p. An orientation may record signs but cannot, without those marks, implement the jet map or its inverse. Nor does this prove a corresponding flexibility for a fixed familiar automorphic family.
