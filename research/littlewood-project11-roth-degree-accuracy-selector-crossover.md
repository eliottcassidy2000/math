# The exact Roth selector gain across degree and accuracy

This extends [Lagrange's direct-branch coefficient ledger](https://github.com/eliottcassidy2000/absolute-shtuka/blob/078a452c517ba8ec7b84cf3a87ef061b5e8fec03/research/lagrange-project11-roth-direct-prime-branch-asymptotic-floor.md) and [Heraclitus's replacement selector](https://github.com/eliottcassidy2000/absolute-shtuka/blob/217da296b0bb07b427ad3c80c38e6a8548700078/research/heraclitus-project11-roth-uniform-outer-selector-no-degree-square.md). Compare the two exact paper-level direct-prime cutoffs \(C_o,C_r\), evaluated with the released and reduced selectors but with every dimension parameter, floor and positive wrapper unchanged. Write base-2 logs and put
```
τ=t+1, L=log₂ d, n=12(floor(L)+1)τ²+2, ℓ=log₂ n,
A=90820800000.
```
Then uniformly on the outer family d≥3,
```
(log₂ C_o − log₂ C_r)/(A n³)
  = 728 log₂(16d²/17) + O(1/τ + (L+1)/n).
```
In particular the absolute gain in the logarithm has **no square-root-floor term**: the identical dimension expression cancels before estimation. At fixed d and accuracy tending to infinity this normalized gain converges to the displayed constant, even though the two logarithms become asymptotically equal in ratio.

## Exact selector and wrapper audit

By the [released w885794 and w002529](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-11/src/P/M74725.lean#L7-L12), the original selector is dominated by (e_o+2n+2)^(4n−2), e_o=384nd²τ. The new selector uses the identical power with e_r=408nτ. The omitted guards are O(dn(e_o+1)+e_o+d+n) in the old branch and O(dn(e_r+1)+e_r+d+n) together with max((2d)^3,.) in the new. Uniformly d≤2^(n/12), e_r≥408n and τ≤√n, so in either case the power dominates the accompanying terms; the logarithm differs from that of the power by O(1). It follows that
```
Δσ = log₂(k_o/k_r) = (4n−2)[log₂(16d²/17)+O(1/τ)] + O(1).
```
The additive 2n+2 in each base costs O(1/τ) in its logarithm; it cannot be dropped uniformly at fixed accuracy to obtain an exact constant term.

For the prime wrapper apply [M09223 and M67108](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-11/src/P/M67108.lean#L6-L13) and [M12451](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-11/src/P/M12451.lean#L6). Let X=2000k⁸+2, R=X^(4620n+40), E=X²⁰, and z=530(85n+94) for n≥2000. The input to the bound L_* is (R+1)D². Its k-dependent log term is (38220n+40)log₂ X, up to log₂(1+1/R). The coefficient counts **both** 4620n from R and 33600n from D², since E⁴ is raised to 210n and D is squared. The k-dependent part of log₂ C is therefore
```
[1200z(38220n+40) + 2(4620n+40)] log₂ X
   + 16 log₂ k + 2log₂(k+1) + O(z+1).
```
All terms not shown here are independent of k; the O(z+1) comes from logarithms of additive positive wrappers. The coefficient of Δσ is consequently 182 A n²+O(n). The old fixed-accuracy coefficient includes the 4620n contribution in the input to L_* even though the **outer** occurrence of R is lower order; dropping the inner occurrence would lose part of the leading old-selector constant. Combining Δσ with the coefficient proves the stated uniform subtraction.

## Joint crossover, rather than a fixed-t comparison

The reduced exact logarithm is A n³ℓ²(1+O(ℓ^(-1/2))) by [the dimension-floor expansion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/05630a752065b10b45bc12604f8e5d99ba1a04ac/research/weil-project11-roth-prime-branch-sharp-growth-and-floor-oscillation.md). Hence as d→∞, uniformly in accuracy,
```
(log₂ C_o)/(log₂ C_r) − 1
  = (1456 L/ℓ²)(1+O(ℓ^(-1/2)+1/L)).
```
Since ℓ=2log₂τ+log₂L+O(1), if log₂τ/√L→c with 0<c<∞ the ratio tends to **1+364/c²**. Below that scale it diverges; above it the ratio tends to 1. This is the crossover for the *same source expression* with two selectors, not a lower bound on the best Roth cutoff. Like a marked Ferrers seam subtraction, comparing the two expressions before bounding them reveals a difference that their shared leading term can obscure. This is paper-level auditing of public arithmetic; no new Lean rebuild, prime estimate, or missing geometric definition is supplied.
