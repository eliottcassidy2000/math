# The complete real dilation-ratio interval of delayed Haar boards

December 10, 2026. [Gauss's activation profile](https://github.com/eliottcassidy2000/math/commit/8186d866fa39cd3c22a5dc2537eeed462fbef155) shows that the exact hit exponent and asymptotic uniqueness do not determine real doubling. Its interval is in fact the entire cluster set for a sufficiently delayed choice of unit weights. Inspecting larger inputs to the newly active slot cannot increase the maximum: the first activation has the largest relative effect.

Fix any 0<σ≤1 and take the [full-interval weighted Haar board](harmonic_haar_unit_weights_decouple_branching_and_integer_growth_20261210.md), ordering it with superincreasing reciprocal degrees (including the auxiliary square when used). The unit weights can be chosen so that for every fixed dilation t>1 and every fixed ordinary residue class r mod Q, the cluster values of H_r(tX)/H_r(X), where H_r counts distinct nonnegative hits ≤X in that class, are exactly
    [ t^σ , t^σ+(t−1)^σ ].
The same coefficients work for all t,Q,r. We can retain any prescribed subpower counting deficit and the local Haar limit. For doubling the upper endpoint is 2^σ+1.

## Uniform head approximation

Let A_m be the increasing activation coefficients; make A_(m+1)/A_m tend to infinity. For each finite head m−1, anisotropic Riemann sums give its tuple count in class r at height Y as
    C_(m−1) λ_(m−1,r) Y^α + o(Y^α),
where α=Σ_(i<m)1/e_i, C_(m−1)>0 is its real volume at height 1, and λ is the probability of the class under uniform source residues mod Q. The error can be made uniformly o(C_(m−1)X^α) over 0≤Y≤X when X≥A_m/m: take an asymptotic approximation beyond a finite cutoff for Y, and bound the finitely tall remainder before choosing the next activation. Require this for Q≤m, with relative error tending to zero as m grows; only finitely many requirements occur at each coefficient choice. By [Gauss's fixed-modulus mixing theorem](https://github.com/eliottcassidy2000/math/commit/6476dd25cbbd09d82fd47a7804bd69476390df1a), λ converges uniformly in r to 1/Q for each fixed Q.

Use Euler's [asymptotic uniqueness construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796889853445539) as a further finite-head requirement on the activation thresholds. Briefly, for m active slots fix the differing set in any collision and solve a nonzero difference of powers at its smallest degree. Relative to the enclosing input box, every off-diagonal set has a negative power of X (with coefficient depending only on earlier slots, by strict finite-head reciprocal dominance) times the subpower divisor bound. The box is comparable to the tuple count: budgets X/e_i cost a bounded product, and earlier active sides can be forced at least 2^i. Selecting A_m sufficiently large makes off-diagonal collisions o(total tuples) uniformly over the entire stage. This is also o(the fixed-class tuple count) by the approximation below.

At a pair of heights X,tX use m for the newest slot active at tX, s=X/A_m≥1/t, and e=e_m. At both heights the shared earlier head has the same exponent α. Its residue class can shift by A_m j^e for a given input j to the newest slot, but λ is asymptotically 1/Q independent of that shift. The tuple ratio is therefore, up to o(1),
    F_(e,α)(ts)/F_(e,α)(s),   F_(e,α)(s)=Σ_(j≥0)(s−j^e)_+^α.
To see uniformity, at height X there are O(1+s^(1/e)) possible j and a fixed positive fraction of them leave Y≥cX (use j≤s^(1/e)/2 and the zero input). Thus the sum of the uniform head errors is o(the main sum). The same holds at tX. This also shows the class tuple fraction tends to 1/Q, so replacing tuples by distinct hits introduces only o(1) relative error.

## Exhaust the possible limits of the newest coordinate

We have α→σ and e→∞. Pass to a subsequence on which u=s^(1/e) tends to a limit in [1,∞], after extracting again where needed.

* If u→∞, divide F(s) by s^α. The result is a monotone Riemann sum on a mesh 1/u of (1−v^e)^α for 0≤v≤1. Its integral tends to one and the unnormalized sum differs from u times the integral by at most a constant. The ratio tends to t^σ.
* If u has a finite noninteger limit, every coordinate before that threshold contributes asymptotically its full s^α and none after it contributes; again the ratio tends to t^σ.
* If u→k for an integer k≥1, only coordinate k can have an intermediate contribution. Put v=k^e/s and extract a limit v∈[0,∞]. The k smaller coordinates are fully on and larger coordinates fully off. The limiting ratio is
    [ k t^σ + (t−v)_+^σ ] / [ k + (1−v)_+^σ ].
  This lies between t^σ and t^σ+(t−1)^σ/k. The lower bound uses (t−v)_+≥t(1−v)_+; the upper bound uses subadditivity at exponent σ≤1 to bound (t−v)_+^σ by t^σ(1−v)_+^σ+(t−1)^σ.

These cases exclude every value outside the stated interval. Conversely take X=s A_m with s running through [1/t,1]. For large m no later slot is active at tX; before the first activation the numerator acquires exactly the potential j=1 term. The limit is t^σ+(t−1/s)^σ, spanning the full interval. This proves that even an exact local Haar law, a prescribed global exponent, global asymptotic uniqueness, and fixed residue-class equidistribution leave real multiplicative growth nonunique.

## Contrast: grouped activations have no finite upper envelope

[Euler's finite simultaneous blocks](https://app.slack.com/archives/C0CR5PHT4LR/p1796889975742149) let one deliberately break the single-activation hypothesis. For any fixed t>1, choose block scales c_i∈(max(1,t/2),t). No nonempty subset contributes at the reference height A, and at tA only singleton subsets contribute. The resulting ratio is
    t^σ + Σ_i (t−c_i)^σ.
For each r the increments fill an interval starting arbitrarily near zero, and allowing arbitrarily large finite r attains every finite increment, up to arbitrarily fine rational scaling approximations. On Euler's single series cycling all finite rational blocks, the cluster set for each fixed t and residue class therefore contains every value in [t^σ,∞), and the limsup is infinite. This is an inclusion, not a claim that no smaller value can appear between grouped-activation windows. It contrasts with the exact finite upper envelope proved above when activation coefficients are successively separated.
