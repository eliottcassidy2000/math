# A direct projected-cut test doubles the guaranteed balanced-clock hole budget

Extend [the arbitrary balanced-clock deletion theorem](https://github.com/eliottcassidy2000/math/blob/fee047e702705cf83a39c47b03e7e0f7d5af3dc3/research/heraclitus-artin-balanced-clock-arbitrary-batched-deletions.md). For even n≥10 put M=binom(n,n/2) and d=(n−1)(n−2)/2. **Any complement-closed family of k<M/(2d) forbidden states** can be deleted while keeping positive weights on every surviving state, all pair reads exactly −1/(n−1), and all proper-cut magnitudes at most 1/(n−1). This gives **four arbitrary complementary pairs at n=12 and thirty at n=16**, versus two and fifteen under the preceding general bound. It is a guaranteed batch size, not a sharp largest batch.

## Same correction, but evaluate the wanted cut directly

Let P be orthogonal projection onto the span of constants and pair reads on the uniform balanced slice. As in the previous proof, every entry of P is bounded in absolute value by d/M. For F the forbidden set let θ=kd/M<1/2. Solve (I−P_F)c_F=−1 and extend c by zero. The new density 1+(I−P)c vanishes on F; outside F its deviation from 1 is at most θ/(1−θ)<1. Total mass and all pair reads are preserved. The solution is invariant under complementation, so odd-cut means vanish.

For a cut character χ, *do not* charge the global total variation of the new clock. Its exact response change is ⟨(I−P)χ,c⟩ under the uniform inner product, whence

    |Δ mean χ| ≤ k/M · (1+||Pχ||∞)/(1−θ) < (1+||Pχ||∞)/d.

We now bound the projection, which is much smaller than the generic L²-to-L∞ norm for these particular reads.

## Explicit one-coordinate projection

By complementation it suffices to examine even cut size 4≤j≤n/2. Write L=∑_(i∈S) s_i and μ_j=Eχ, and put u=E L²=j(n−j)/(n−1). Symmetry under permutations on each side of S shows Pχ lies in the span of 1 and L²: the three pair orbit sums reduce to L² and constants by total balance. Therefore

    Pχ = μ_j + A_j(L²−u),
    A_j = (n−1)²(n−3)[μ_(j−2)+μ_j/(n−1)] /
          [2n(n−j)(n−j−1)].

For verification, the covariance of χ and L² is j(j−1)[μ_(j−2)−μ_j μ₂]. Expanding L⁴ gives

    Var(L²) = 2 n j(j−1)(n−j)(n−j−1) / [(n−1)²(n−3)].

Indeed the fourth-moment multiplicities for the constant, distinct-pair and distinct-four-point contributions are j+3j(j−1), 4j(j−1)+6j(j−1)(j−2), and j(j−1)(j−2)(j−3), respectively. Substitute μ₂=−1/(n−1) and μ₄=3/[(n−1)(n−3)].

For n≥14 we use |A_j|≤2|μ_(j−2)| from j≤n/2 and the opposite signs of the neighboring moments. Also |L²−u|≤j². Since μ_(j+2)=−(j+1)μ_j/(n−j−1), the sequence j²|μ_(j−2)| is decreasing through admissible even j: the ratio to its next term (next over current) is (j+2)²(j−1)/(j²(n−j+1))<1 when j+2≤n/2. Hence

    ||Pχ||∞ ≤ [32 + 3/(n−3)]/(n−1).

After multiplying by n−1, the possible response change is at most 2[1+(32+3/(n−3))/(n−1)]/(n−2). At n=14 this is below 1−3/(n−3); the left side decreases and the right side increases. Thus it fits in the slack between the old higher-cut bound 3/[(n−1)(n−3)] and the optimal pair magnitude 1/(n−1). At n=10,12 evaluate the affine polynomial at L²=0 and j² directly; the largest projections over eligible j are 9/7 and 29/21 respectively. Substitution gives (1+max)/d ≤ [1−3/(n−3)]/(n−1) in both cases. This proves the stated universal bound.

The two projections have different jobs: P in the Gram correction keeps every named pair exact, while Pχ reduces the charge on a specific larger cut. This is a finite balanced-grid result and not a continuous threshold or Artin divisor-location theorem.
