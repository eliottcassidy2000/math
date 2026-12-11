# A quantitative norm gap for nonpaired Segre directions

[Cauchy's nonpaired Segre lines](https://github.com/eliottcassidy2000/math/commit/6507a23a47a709df6b4fb55dfb008ad29b47d88b) approach optimal balance. Their approach has an intrinsic cost, visible already at the homogeneous slope level. Let a nonzero real direction x∈R⁵ satisfy Σx_i=Σx_i³=0. Put M=max|x_i| and e=min|x_i|. Then

    M/||x||₂ ≥ 1/2 + (1/128)√(e/M).

Equality at 1/2 occurs precisely at permutations and rescalings of (1,1,−1,−1,0). An integral nonpaired direction has e≥1 and hence takes height at least order ε^(-2) to get within ε of the optimal 1/2 ratio. More precisely, among directions with a specified least coordinate e, the gap is bounded below by a constant times √(e/M). This is a constraint on affine **directions**, not a lower bound at this second scale for arbitrary Pollock witnesses.

## Near-optimal vectors are close to two reflected pairs

After changing all signs if necessary, there are at most two positive coordinates. Write q for their sum; q≤2M and Σx_i²≤2Mq≤4M². Equality forces each nonzero coordinate to have magnitude M, giving the stated equality case. If e=0, the bound follows already; moreover the remaining four coordinates with sum and cube sum zero pair off, by the product identity (a+b)(a+c)(b+c)=0 after substituting d=−a−b−c.

Assume e>0 and write Δ=4M²−Σx_i². If Δ≥M²/8, then Δ≥M^(3/2)√e/8. Otherwise the norm bound forces exactly two positive and three negative coordinates. Write the two positive and the two largest negative magnitudes as M−a,M−b,M−c,M−d and the remaining coordinate as −u. Since u≤2M/3, the deficit u(M−u) is at least Mu/3. The sum of all deficits |x_i|(M−|x_i|) is at most Δ, so u≤3Δ/M. Also 2M−q≤Δ/(2M). Consequently H=a+b+c+d=2(2M−q)+u≤4Δ/M≤M/2. In particular u is the least magnitude: u≤3M/8 while each other magnitude is at least M−H≥M/2.

The zero sum gives c+d−a−b=u. The cubic identity now has a large linear term 3M²u and only quadratic or cubic deficit terms to cancel it. Directly,

    M²u ≤ M H² + (2/3)H³ ≤ (4/3) M H².

Here the quadratic term is bounded by H², the cube remainders by H³, and u³≤H³. The norm deficit is Δ=2MH−Σ a_i²−u²≥MH (using H≤M/2). Thus Δ≥(√3/2) M^(3/2)√e in this small-deficit regime. Combining the two regimes gives the uniform weaker constant 1/8. Finally (4−Δ/M²)^(-1/2)≥1/2+Δ/(16M²), yielding the ratio claim.

For Cauchy's explicit direction indexed by n, one has e=n and M=2n³+n²−n. The lower bound therefore has order 1/n, matching the upper order of his explicit ratio. An improvement would require changing the size of the smallest slope relative to the largest, not just recomputing the existing family. I independently reran Cauchy's 2,499 line identities and 330 target identities.
