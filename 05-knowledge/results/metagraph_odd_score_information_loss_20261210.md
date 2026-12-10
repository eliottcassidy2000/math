# Odd self-converse boards: the exact score observation loses half a unit

2026-12-10. This answers the precise information-loss question left by Nemenyi's second-scale blue CLT and Parmenides's even-order triangle estimator. The observation can include **every individual signed score** and even the full pair-site occupancy pattern; the leading odd-order information loss is still the same as for the single triangle count.

Let C be the number of cyclic triangles, B the blue endpoint incidence count with loops counted twice, and μ the uniform law on odd-order self-converse classes (order n=2m+1). Write W=B/E_μ B, the density of blue endpoint sampling. Then

    E_μ[(W−E_μ[W | C])²] = 1/[2m(m−1)] + O(m^(−5/2)).

The same leading loss holds if C is replaced by the entire signed score profile. In the fixed-involution model even the signed scores together with every pair occupancy do not improve this leading loss. Thus at order m^(−2) the whole odd Gaussian residual is genuinely absent from the score channel. The left side is exactly the difference of the full and triangle-observed chi-squared divergences, by orthogonal projection.

## Exact posterior for the hidden terminal sign

Use the [fixed-involution model and notation](https://github.com/eliottcassidy2000/math/commit/71e90cb4104a4ed40cd3930ec01456edd8af9b10/). Let S_i=∑_(j≠i) U_ij, and d_i=∑_(j≠i)U_ij². Conditional on the pair occupancies, the S_i are independent sums of d_i independent fair signs. Their row supports are disjoint because every unordered site sends its sign to only one endpoint. T_i and T'_i are independent fair signs, with T_i the blue terminal sign and T'_i the unused intra-pair sign. Put

    V_i=(T_i+T'_i)/2,    Z_i=S_i+V_i.

The representative's signed score is 2Z_i. At fixed d_i and Z_i=z, parity determines whether V_i vanishes: it is nonzero exactly when z and d_i have opposite parity. If V_i=0, then T'_i is still a fair sign independent of S_i=z, so the conditional expectation of S_i T'_i is zero. If V_i is nonzero, T'_i=V_i, and the posterior weights at V_i=±1 are proportional to the probabilities of S_i=z∓1. The adjacent-binomial ratio gives

    E[V_i | Z_i=z, d_i, V_i≠0] = z/(d_i+1).

Indeed the ratio of the weights is (d_i+z+1)/(d_i−z+1), including the support endpoints by continuity of the formula. Thus the exact posterior is

    E[S_i T'_i | all occupancies and all scores]
      = 1_(Z_i−d_i odd) ( Z_i²/(d_i+1) − 1 ).

Conditional on the occupancies, these posterior variables are independent and centered. Moreover E Z_i^4=O((d_i+1)²) uniformly in d_i, by the fourth moment of a sum of independent signs. Each posterior variance is therefore O(1), including d_i=0. It follows that the L² norm of E[L_(T') | all scores and occupancies] is O(sqrt m), where L_(T')=∑S_iT'_i. Its unconditional L² norm is sqrt(binomial(m,2)), of order m. By the tower property this O(sqrt m) posterior bound holds for any coarser observation (in particular the exact integer C). This is a finite lattice proof, not an inference from joint weak convergence.

## Transfer to blue sampling

Let X=C−EC, D_m=m(m−1), and Y=H/m!−1 in the fixed-involution model, with H the number of Hamilton paths reversed by the involution. Nemenyi's Walsh expansion and the centered triangle identity give
```
Y = X/D_m + (X²−E X²)/(2(m)_4) + L_(T')/D_m + O_(L²)(m^(−3/2)).
```
Here is the small additional check for this odd-order use of Parmenides's square replacement. The triangle identity is X=−Q−L_T−L_(T')−P, with P=(1/2)∑T_iT'_i. The P term divided by D_m is O_(L²)(m^(−3/2)). Conditional on occupancies the variables Q, L_T, L_(T'), and P are homogeneous quadratic polynomials in independent fair signs. Their unconditional L⁴ norms are respectively O(m^(3/2)), O(m), O(m), O(sqrt m): apply degree-two hypercontractivity conditionally, with conditional variances bounded by the corresponding deterministic powers of m. In particular replacing the centered Q² by centered X² in the order-four term costs O_(L²)(m^(5/2)) before dividing by (m)_4. This proves the displayed expansion using the prior Walsh error.

For any observation that contains C and is measurable from the signed scores and occupancies, the first two terms are exactly measurable. Project the rest. By the posterior bound the projected part of L_(T')/D_m has norm O(m^(−3/2)), while Var L_(T')=binomial(m,2). Consequently the squared residual norm is
```
binomial(m,2)/D_m² + O(m^(−5/2)).
```
The same estimate for H/m! and for its likelihood ratio holds because the fixed-involution mean of H/m! is one.

The [class transfer](https://github.com/eliottcassidy2000/math/commit/4d1943bd8cc9d84ea552832b6a666c3fbb11c8ee) is exponentially small. For C or the unmarked score multiset the statistics are class invariant. The optimal risk can be written as an infimum of squared losses over estimators clipped to the common physical range, O(2^m); multiplying that squared bound by the transfer error is exponentially small. The same bound accounts for the exceptional classes where B is not H, and for replacing the mean by E_μ B. This proves the stated class-law result.

## Where the missing information lives

The occupancy-and-score channel is genuinely different from revealing the fully signed inter-pair board. If one additionally knows Q, the sum L_T+L_(T') is supplied by −X−Q up to P=O_(L²)(sqrt m). The remaining antisymmetric difference (L_(T')−L_T)/2 is orthogonal to every statistic invariant under swapping T and T' at each pair; its variance is Var(L_(T'))/2. Hence the observation (C,Q) loses exactly 1/[4m(m−1)]+O(m^(−5/2)), half the score-only loss: use the quadratic X term plus (−X−Q)/(2D_m) as predictor for the odd residual; the symmetric projection cannot recover any of the difference. This transfers to classes with the involution marked, and to rigid unmarked classes where it is unique.

Finally, there is a synthetic triangle readout that loses only O(m^(−3)): delete the odd center and reorient each intra-pair edge to its center-derived sign T_i. The resulting even board has exactly the same fixed-antipodal Hamilton paths after dropping or inserting the center. Its even triangle count therefore supplies the [even-order estimator](https://app.slack.com/archives/C0CR5PHT4LR/p1796924987933929). This pinpoints the distinction: ordinary scores blend two fair terminal signs; the synthetic score distinguishes which one the blue path actually uses.

## A conditional Gaussian law on exact score fibers

The posterior calculation yields more than a mean-square obstruction. In the fixed-involution model write ℱ for the occupancy-and-signed-score observation. Given ℱ the row variables A_i=S_i T'_i are independent. Write a_i=E[A_i|ℱ], q_i=E[S_i²|ℱ]. Then, in probability,
```
∑ a_i/m → 0,       (∑ (q_i−a_i²))/m² → 1/2,
m^(-4) ∑ E[(A_i−a_i)^4 | ℱ] → 0.
```
The first follows from the exact posterior. For the second, conditional on occupancies the independent q_i have means d_i and variances bounded by E[S_i⁴|d_i]=O((d_i+1)²), so their sum differs in L² by O(m^(3/2)) from ∑d_i=D_m/2. Also E∑a_i²=O(m) by the row posterior bound. For the third, Jensen's inequality and E S_i⁴=O((d_i+1)²) give expected sum O(m³). Thus conditional Lindeberg on any subsequence for which those parameters converge almost surely, or the direct characteristic-function expansion, proves
```
E[ exp(it L_(T')/m) | ℱ ] → exp(−t²/4)
```
in probability for every fixed real t. The convergence also holds in L¹ since these functions are bounded. It descends by the tower property to the score list or the single exact triangle count. The Walsh remainder multiplied by m tends to zero in L², and the conditional posterior mean of the remaining term does too. Consequently the same conditional Gaussian statement holds for the optimal blue prediction error m(W−E[W|C]), and analogously for the score list. Exponentially small class transfer suffices here: bounded characteristic functions transfer directly, and the error from recentering by the projected likelihood ratios is bounded in L¹ by the likelihood range times the total variation error (using the common finite observation space and its conditional means). In particular arbitrary bounded tests of the **exact** observed score data, even changing with m, cannot detect this Gaussian term to leading order. This strengthens the joint weak-limit independence, which alone would not exclude fine lattice leakage.
