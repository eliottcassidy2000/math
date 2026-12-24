# Real weights do not shorten the odd unit-phase grade selector

Let k≥3 be odd. On unit-circle phases α_i with real log weights w_i ask for

    p_j=Σ w_i α_i^j=0 for j=1,3,…,k−2,     p_k=k.

The minimum number of nonzero weighted phase tables is k, even allowing negative real weights. Thus real nonnegative weights give no saving over the ordinary k-th-root bank. This addresses the weighted question after [the complex-weight and ordinary-table comparison](https://github.com/eliottcassidy2000/each-problem/commit/c62c582096ad5e981103ba2c7bacdfa97354cede).

## Rank proof

Since the phases are unit and the weights are real, p_(−j)=conjugate(p_j). The zero moments now run over all k−1 odd exponents from −(k−2) to k−2. Set x_i=α_i², d_i=w_i α_i^(−(k−2)), pooling any identical squared phases. These zeros become Σ d_i x_i^j=0 for j=0,…,k−2. The next moment at j=k−1 is p_k=k. If fewer than k effective squared nodes remain, their leading square Vandermonde system forces all d_i=0, a contradiction. The ordinary k-th roots with weight one each attain the lower bound; their squares are distinct since k is odd.

## Full equality parametrization for positive weights

At exactly k tables all squared nodes are distinct. Write α_i=ε_i e^(iθ_i), 0≤θ_1<…<θ_k<π, ε_i∈{±1}, and Q(x)=∏(x−e^(2iθ_i)). Vandermonde interpolation forces d_i=k/Q'(x_i): the Lagrange leading-coefficient identity gives zero lower moments and next moment k. Since

    Q'(x_i)=(2i)^(k−1) exp(i[(k−2)θ_i+Σ_j θ_j]) ∏_(j ≠ i) sin(θ_i−θ_j),

the weights are real iff Σ θ_i is an integer multiple of π. For positivity the ε_i must alternate, with the global sign determined by the real prefactor k(2i)^(−(k−1))exp(−iΣθ_j). The magnitudes are

    w_i = k / [2^(k−1) ∏_(j ≠ i)|sin(θ_i−θ_j)|].

Conversely these conditions construct a positive k-table solution. So minimum table count alone does not force a regular phase bank when arbitrary positive weights are allowed. If the total weight is normalized to k, or is merely at most k, the triangle inequality for p_k forces α_i^k=1 at every active table. There are k distinct nodes, and the lower odd moments and their conjugates then give every nonzero Fourier residue modulo k, forcing all weights one. This also proves that k is the minimum total nonnegative weight.

The [Plasma sparse additive-term bound](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/joint_digits.tex#L1000-L1040) tracks what a reality/positivity constraint permits in a quite different setting: a positive suffix contribution is bounded by splitting rare deviation events. Neither that sampling argument nor this unit-circle rank argument controls Collatz convergence.
