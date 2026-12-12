# Erdős #50: fixed-power prefixes determine the exact local tangent

This strengthens [the elementary nonmonotone-prefix converse](./kaczynski_erdos50_nonmonotone_prefix_tangent_converse_20261212.md) and complements the repository's [forward power-saving cutoff theorem](https://github.com/eliottcassidy2000/math/commit/658f559f34a9140d199ad2ad4a994df0489dd101). It is not a proof that a finite positive tangent is impossible.

Use μ for the distribution of the independent sum ∑_p B_p log(p/(p−1)), with P(B_p=1)=1/p; ν_Y is the prefix law up to Y. Fix t>0 and λ finite nonnegative. If α>30/43 is fixed and m^α≤Y(m)≤m (no monotonicity of Y), then the full law has flat tangent λ at t if and only if the scaled prefix laws do, on windows of size 1/m. The forward direction is the known marked-prime argument. The reverse below uses a weighted variation estimate with asymptotic contraction ratio at most 1/α−1.

## Packets and test mass

Set r=1/m, a(p)=log(p/(p−1)), w_p=1/(p−1), and T_mid for the distribution of the bits in Y<p≤m. Put p_0=∏_(Y<p≤m)(1−1/p). The positive measure T_mid has coefficients p_0 times products of distinct w_p. Its signed convolution inverse D has empty coefficient a_0=1/p_0 and coefficients a_0 (−1)^k ∏ w_p^(j_p), for multiplicities j_p≥0, k=∑ j_p. These expressions converge absolutely, with bounded exponentially tilted absolute mass (for every fixed tilt and sufficiently large m). The ratio of absolute nonempty mass of D to a_0 is ∏(1−w_p)^(-1)−1≤1/α−1+o(1), uniformly in Y, by the prime harmonic sum. Also μ*D=ν_Y*T_{>m} and E T_{>m}=o(r).

We give one estimate for the nonempty packets, valid for either expansion. Let g be a fixed Lipschitz function supported in [−2,2] and test its translate/scaling around t at scale r. Suppose the tested measure has radial mass ≤C v at t for v≥r up to a fixed small radius; the same estimate below applies to a signed difference against λ times Lebesgue measure when its total variation has that radial bound. Choose the smallest active prime p in each packet. With other marks fixed, let A' be their jump sum and j the multiplicity of p. In a shell P≤p<2P the test is supported in a region of width O((k+1)/P) around t. Given an input point, the allowed p lie in an interval of length O(rP²/j), since |a'(p)|=1/[p(p−1)]. Brun–Titchmarsh bounds the number by O(rP²/log m): apply it to an enclosing interval of length O(rP²), whose logarithm is comparable with log m because P≥m^α. Multiplying by w_p^j and the tested radial mass yields

    O((C+1) r (k+1) 2^j P^(1−j)/log m)

times the passive weights. For radii outside the fixed small range use total mass one, or the elementary interval bound for Lebesgue measure in the fixed-k applications. Summing over shells and passive multisets with a fixed exponential tilt shows that discarding k>J costs O((C+1)r·2^(−J)) for probability laws, with an implied constant independent of m,J. Repeated active primes save P^(-1), and passive repetitions save O(∑ w_p²)=o(1). The top range p>m/log m has O(log log m) shells and costs o_J((C+1)r) in the fixed-k part. Thus we may work with k≤J, distinct marks, and p≤m/log m. For signed differences involving Lebesgue, the high-k error follows by applying the probability-law estimate and estimating the Lebesgue convolution term directly by r||g||_1 times the high-k packet mass.

Hold passive marks fixed. The smallest active prime runs through one clipped interval [Y,Pmax], with Pmax≤m/log m and no passive mark smaller than Pmax. Uniform short-interval PNT of [Guth–Maynard, arXiv:2405.20552](https://arxiv.org/abs/2405.20552), together with Brun–Titchmarsh on residual shorter intervals, replaces its prime sum by the integral with weight dp/(p log p), at total error o_J((C+1)r). Here are the uniformity details: on a dyadic shell the kernel has support length O(rP²) in the prime variable and bounded variation by a constant depending on g. Since α>30/43, for sufficiently small fixed η>0 we have rP² m^(−η)≥P^(17/30+η). Thus the discrepancy on any subinterval of the kernel support is o(rP²/log P), using short-interval PNT down to rP² m^(−η) and the sieve bound below it. Abel summation against the kernel and w_p gives o(rP/log P) pointwise. The tested law contributes O_J((C+1)/P) there, and the errors sum over shells and over the passive weights. The discrete-to-continuous difference between 1/(p−1) and 1/p is negligible by the same count.

## Weighted variation with a single pair of endpoints

Put x=t−Z for the tested input Z and v=a(p). The smoothed active weight is w(v)=(p−1)/log p; it decreases with v. Its support is one interval [v_−,v_+], and the kernel is

    K(x)=∫ g((A'+v−x)/r) w(v) dv.

We have v_−≥r log m and A'≤(J−1)v_−. Extend w by zero. Translating the variation measure dw against the g-kernel and then integrating x gives

    ∫ x |dK|(x)
      ≤ r ||g||_1 ∫ (A'+v+2r)|dw|(v)
      = r ||g||_1 [∫ w(v) dv + 2(A'+v_−+2r)w(v_−)]
      = r ||g||_1 [∫ w(v) dv + O_J(1/log m)].

The equality uses integration by parts in one clipped interval, including its two endpoint jumps. Do not split the interval into dyadic pieces in this step: that would charge the endpoint cost repeatedly. Because K is supported in x>0 and tends to zero at both ends, testing it against any measure or signed difference whose one-sided cumulative at x is bounded by C' x costs at most C' times the displayed variation bound. The ordinary PNT compares ∫w with the total active-prime mass with o_J(1) error. All relevant x are at least r log m−O(r) and at most O_J(1/Y).

## Radial bootstrap without assuming a derivative

Assume the prefix tangent. Fix large M, H=1/M and small fixed r_0. Define C_M as the maximum of 1 and the two one-sided masses of ν_M divided by v, over H≤v≤r_0, assigning t to the left interval. For small r=1/m≥H, the future T_(m,M] has mean O(r/log m). Moving-radius domination ν_m([t−v,t+v])≤2ν_M([t−v−r,t+v+r]) for v≥r follows by coupling with T≤r. In transferring ν_m windows into ν_M windows, discard the contribution from T>η_m r, where η_m=(log m)^(-1/2): domination at radius r+T and Markov outside a fixed radius give error o((C_M+1)r). The other shifts enlarge the one-sided interval by at most η_m r.

Apply smooth majorants g of either enlarged interval with ||g||_1≤1+ε and ||g||∞≤1; fix ε before shrinking r. In ν_m=ν_Y*T_mid the empty packet contributes O(r) by the assumed tangent. For the positive nonempty packets the tested law is ν_Y. It has a coarse radial bound O((C_M+1)v) by coupling with no middle bits (probability p_0 bounded below) and future tail small. At x≥r log m−O(r), the sharper bound for the left cumulative is

    ν_Y([t−x,t]) ≤ C_M [x+max(H,η_m r)]/[p_0 P(T≤η_m r)]
                    = (1+o(1)) C_M x/p_0,

by the same coupling with the actual ν_M chart. Assigning t to the left makes the extra right sliver harmless even if ν_M has atoms. The weighted variation calculation then bounds the positive nonempty contribution by
(1+ε)(1/α−1+o(1)) C_M r, up to O((C_M+1)r·2^(−J))+o_J((C_M+1)r). Choose ε small, J large, then r small. Since α>1/2 the coefficient of C_M is strictly below one. All bounds are uniform for M≥m; larger fixed radii are trivially bounded. Taking the defining supremum proves C_M=O(1). Adding the full p>M tail, with o(H) mean and the same moving-radius estimates, proves the radial bound for μ.

## Signed contraction for the exact slope

Now let Δ be the maximum of the limsup absolute errors of the two one-sided slopes of μ from λ, finite by the radial bound. The law μ*D=ν_Y*T_{>m} has the assumed tangent: for ν_Y use its coarse radial bound from mid-absence and the now bounded μ, and transfer with the independent o(r)-mean far tail. Subtract λLeb, which convolves with the unit signed mass D unchanged. For η=μ−λLeb the left cumulative on the support of a fixed-J kernel is bounded by (Δ+o_J(1))x. Weighted variation and the normalized absolute nonempty packet mass give, for fixed g,

    limsup |∫ g((Z−t)/r) dη(Z)| /r
        ≤ ||g||_1 (1/α−1) Δ.

Here the empty coefficient is a_0≥1; divide first by a_0 and use the near-zero tangent of η*D. Then let J→∞. Smooth upper and lower approximants to the two one-sided unit windows with norms tending to one give Δ≤(1/α−1)Δ, so Δ=0. This proves the reverse for nonmonotone cutoffs throughout the existing forward exponent range. It does not assert that the exponent is optimal or that the resulting positive λ is impossible.
