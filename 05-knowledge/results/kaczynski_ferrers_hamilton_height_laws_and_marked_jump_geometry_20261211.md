# Ferrers Hamiltonian heights: endpoint law and marked sum–product geometry

Two distributional follow-throughs to [Hadamard's clone read](hadamard_ferrers_one_hamilton_read_exact_clone_20261211.md) and [Gauss's adjacent arc gradient](gauss_ferrers_adjacent_arc_gradient_exact_target_20261211.md). The words are chosen uniformly at the stated rail sizes, not as physical histories of the Rule 30 single seed. No universal Chan–Pak conclusion is claimed.

## Whole-height law with a last-R clone

Let a uniformly chosen word of total length N have n_L L's and n_R R's, n_L/N=θ_N→θ∈(0,1). Clone the last R into m copies for fixed m≥1, and write H_m for the resulting count. Let U_θ,V_θ be independent binary reals whose digits are IID Bernoulli(θ), and independently let J have P(J=j)=(1−θ)θ^j for j≥0. Then

    H_m/2^N  ⇒  2^(−J−1) U_θ (2^m−V_θ).

In fact, comparing the finite law with the right-hand side at θ_N, the Wasserstein-1 error is O_m((log N)²/N), uniformly on compact θ ranges. For θ=1/2 put A=2^m, α=log₂(A/(A−1)), and τ=log₂(A/(2z)). The limiting variable has an explicit density on 0<z<A/2:

    f(z)=ln(2) [ α floor(τ) + min(α, fractional_part(τ)) ].

Thus there is a bounded dyadic ripple on top of a logarithmic divergence at zero. More specifically P(Z≤z)=ln(A/(A−1)) z log₂(1/z)+O_m(z) as z↓0, and P(Z>A/2−δ)∼δ²/A as δ↓0.

For θ≠1/2, P(Z≤z) is of order z^(−log₂ max(θ,1−θ)) at zero. At highly uneven rail sizes the limiting height law can even be singular: its Hausdorff dimension is at most 2 h₂(θ), where h₂ is the binary entropy. This is strictly less than one for a nonempty range of θ near either endpoint.

### Proof

Write Q for the backwards-read L=1 word preceding the last R, in Hadamard's convention (its written most significant bit is the first letter of the original word). Let ε_j be the bit of Q at position j from the bottom, and V(Q)=Σ ε_j2^(−j−1). An R before the last R occurs at some zero bit j; its inversion contribution is floor(Q/2^(j+1)). The last R contributes Q, and the endpoint/adjacent terms total O(N). Extending the geometric sum to all j changes it by at most O(1). Thus

    H_m = (2^m−V(Q))Q + O(N),

since the sum of all zero-position prefix contributions is Q(1−V(Q))+O(N), and cloning replaces the final Q by (2^m−1)Q. Leading R padding and trailing L padding are inert for this calculation.

If J_N is the number of L's after the last R, the chronological prefix has length N−J_N−1, and Q/2^N has those chronological digits after the scale factor 2^(−J_N−1). The bottom bits of Q are read from the opposite end of the same prefix. Under fixed rail sizes, any k distinct named bit positions can be coupled to independent Bernoulli(θ_N) inputs with error O(k²/N): expose them successively and use the conditional proportion of remaining L's. Expose K end positions, K beginning positions and K positions just before the located last R (shorten the exposure at any overlap). The same sequential coupling works for those adaptive indices because the next index is chosen from past reads and the remaining coordinates are exchangeable. The event J_N≥K is at most θ_N^K. With K a sufficiently large constant times log N, this gives two independent first-K digit strings and the independent geometric trailing length, except with O((log N)²/N) probability. Truncated binary reals each have error ≤2^(−K); the normalized count is bounded, giving the stated Wasserstein rate.

For fair digits, W=A−V is uniform on [A−1,A]. The product U W has density ∫_(max(A−1,s))^A dw/w. The geometric mixture cancels the dilation Jacobian, leaving f(z)=Σ_(j≥0) f_(UW)(2^(j+1)z). Summing the full logarithm until the last partial term gives the formula. Integrating gives the two stated endpoint asymptotics. For biased digits, the scale of U near zero is 2^(−K) where K is the number of its leading zeros, with independent tail (1−θ)^k, and A−V stays between fixed positive constants. The sum K+J then has geometric tail controlled by max(θ,1−θ), with the extra linear factor in the equal case. The dimension bound follows using typical binary prefixes: at depth k the digit count typical for Bernoulli(θ) has ≤2^((h₂(θ)+o(1))k) possible words. The two typical prefix sets jointly cover full probability eventually (strong law), and the product map on a bounded square is Lipschitz. Count these squares and take a countable union over J.

## Central adjacent flip: exact sum–product law

Now take t L's and t R's, fix the central two letters at positions t,t+1 to RL, and sample the rest uniformly. Write H for the original height and 2q for the jump to LR. Gauss's two outward reads A,B, rescaled by 2^(t−1), converge jointly to two independent uniforms U,V by the same short-bit coupling. His formulas give

    (q/2^(t−2), H/2^(2t)) ⇒ (S,P)=(U+V, UV).

All the other height contributions are O(2^t), and rounding in q is bounded. Conditioning on strong starting and ending tournaments simply fixes the leading L and final R, so now U,V are independent uniform on [1/2,1]. In that strong case the exact limiting joint density is 8/√(s²−4p), supported on 1<s<2 and

    p_min(s)<p<s²/4,
    p_min(s)=(s−1/2)/2 for s≤3/2, and s−1 for s≥3/2.

Each positive square root of the discriminant gives an ordering of U,V, and the change of variables has Jacobian |U−V|. Without strong conditioning the same Jacobian gives 2/√(s²−4p) over U,V∈[0,1]. This specifies a genuine relation between the starting height and the first variation, not two independent marginal laws. In a different fixed-jump ensemble, taking A=2u, B=2(q−1−u) with u uniform in 1,...,q−2 gives H/q²⇒16U(1−U), density 1/(8√(1−z/4)) on (0,4). The limit comes from Gauss's 4AB term and the uniform O(q) remainder; it does not show that integer heights fill their interval.

## Fresh archive lenses

* [One-apex representation mass π²/12](one_apex_join_representation_mass_pi2_over_12_20261106.md): forward digits and the reversed address must be kept jointly. The present law samples fixed-weight rails and has a third trailing-run scale, rather than sampling unrestricted integers.
* [Balanced XOR proper-subset independence](hamilton_xor_uniform_proper_subset_independence_20261210/README.md): small disjoint readouts can decouple without replacing the entire fixed-weight word by a fair tape.
* [Gilbreath binary entry and mixing](gilbreath_binary_entry_20261019/BINARY_ENTRY_AND_EXACT_MIXING.md): keep the terminal geometric wait separate from the following finite binary report.
