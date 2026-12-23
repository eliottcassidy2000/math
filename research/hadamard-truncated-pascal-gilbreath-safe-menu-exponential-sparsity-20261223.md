# Lap 91: truncated Pascal safe prefixes have exponentially sparse next-entry menus

Cursor 000030-fhe-from-sparse-lpn; operational material excluded. Pure Gilbreath integer geometry. Three roots: [circular Pascal boundary Smith](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/circular-pascal-staircase-boundary-smith-compression.md), [fixed-sign beta fences](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/beta-moment-exact-threshold-fences.md), [Frobenius Ferrers degree](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-orbit-frobenius-rank-ferrers-degree.md).

For any nonnegative binary Newton coefficient word c_j with c_0=1, a_i=Σ_j binom(i,j)c_j is a safe infinite sequence: all signed forward differences are nonnegative, so equal absolute differences, and the left boundary is exactly c_j. Consider the specific truncated Pascal prefix a_i=Σ_(j=0)^(d−1) binom(i,j), 0≤i<t, where 2≤d≤t−1. It has exact safe next-entry set consisting of 2^(d−2) disjoint five-consecutive-integer intervals, cardinality 5·2^(d−2), without any approximation.

Indeed the right diagonal b_j=Σ_(r=0)^(d−1−j) binom(t−1−j,r) for j<d, and zero for j≥d. Its tail b_(d−1)=1, so inverse from {0,1} through zeros and 1 gives [0,2]. The next entry is b_(d−2)=t−d+2≥3, mapping to a single interval [b−2,b+2] of size5, excluding zero. For j<d−2, Pascal's identity gives
  b_j=2 b_(j+1)+binom(t−2−j,d−1−j)≥2 b_(j+1)+1.
The same inequality ensures inductively 1+Σ_(k>j)b_k ≤2b_(j+1), so each outward b_j strictly exceeds the largest member of the inverse menu from later entries. Each step doubles the disjoint interval list by reflection and translation, preserving interval length. This proves exact count and closure. The prior one-unit perturbation of the full powers prefix is precisely d=t−1 of this family.

The interval envelope extends to max S=1+Σ b_j and in particular exceeds binom(t−1,d−1). If d=floor(t/3) then the logarithm base two of the safety fraction is at most
   d − log₂ binom(t−1,d−1) + O(1)
   = −t log₂(3/2)+O(log t),
by Stirling and H_2(1/3)−1/3=log₂(3/2). (It is also a two-sided order estimate for the exponent because b0 and sum b differ by at most factor2, and b0 lies between the largest binomial and d times it.) Thus actual nonnegative integer prefixes can have EVERY preceding boundary safe while the next admissible integer fraction falls as (2/3)^t times polynomial factors. This sharp 1/3 optimization within the truncated Pascal rail is the derivative H'_2(α)=log₂((1−α)/α)=1; it is not claimed optimal among arbitrary safe prefixes.

The user’s idea of procedural integers from a column of ones becomes exact: a truncation of the left Newton seed makes a polynomial Pascal family with sparse arithmetic renewal gates. Shannon's separate ANF versus Fourier measures have an analogous all-depth distinction; here the integer backward inverse is much thinner than the parity stencil. This supplies a precise challenge for deriving an adjacency law for primes strong enough for Gilbreath. No claim these artificial prefixes occur as actual consecutive-prime gaps.
