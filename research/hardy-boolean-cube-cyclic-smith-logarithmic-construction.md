# A logarithmic-size Boolean simplex for any cyclic Smith group

[Euler's all-but-one construction](https://github.com/eliottcassidy2000/math/blob/117a6a11a068ea741613a7271616499ece683770/research/euler-boolean-cube-prescribed-odd-smith-groups.md) realizes a cyclic Smith factor s with s+1 Boolean coordinates. A binary expansion reduces this to logarithmically many. For every integer s≥2 there is a square 0/1 matrix of order 2+3 floor(log₂ s) with cokernel cyclic of order s (or use Euler's smaller construction for small s). Add one marked origin to realize it as an affine Boolean bank. In the odd case it still has full binary rank.

Write s=(1 b₁…bₖ)₂. Take generators t,n and a_i,b'_i,z_i for i=1,…,k, with z₀=t. Impose the following relations, each with only 0/1 coefficients:
 
    t+n=0;
    a_i+z_(i−1)=0;
    b'_i+z_(i−1)=0;
    z_i+a_i+b'_i+b_i n=0;
    z_k=0.

Eliminate n, all a_i,b'_i, and then the z_i using their unit pivots. The remaining recurrence is z_i=2z_(i−1)+b_i t, so the last relation is exactly s t=0. This proves the full cyclic Smith claim, not just the determinant. The relation matrix might be read transposed depending on the presentation convention; transposition does not change Smith factors. Its rows are distinct Boolean vectors because nonzero determinant gives independence. As usual, sharing one origin across block-diagonal copies realizes any prescribed invariant factors using the sum of their logarithmic-size budgets.

The logarithmic upper bound is not claimed optimal. The elementary Hadamard determinant bound s≤m^(m/2) gives the complementary lower bound m=Ω(log s/log log s) on the order. This is an integral matrix realization; it does not patch independently chosen local Frobenius maps.
