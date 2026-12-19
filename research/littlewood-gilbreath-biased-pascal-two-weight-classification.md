# Two digit weights classify the local biased cooling limits

In the [iid endpoint-run cooling model](https://github.com/eliottcassidy2000/abstract-structures/blob/e89dccc8cd4bf71ee2dbe34d9f412c6646e1ca92/abstract-concepts/gilbreath-ceiling-cooling-geometric-endpoint-runs.md), finite Pascal output packets at arbitrary high depths have a two-weight description. This unifies [fixed dyadic deficits](https://github.com/eliottcassidy2000/math/blob/543bafe04b349aaeb44d88dce065bd6281776310/research/littlewood-gilbreath-biased-cooling-dyadic-deficits.md) and [fixed offsets above lacunary depths](https://github.com/eliottcassidy2000/math/blob/a2278ce952958622a81780b503851c9461023079/research/cauchy-gilbreath-biased-ceiling-lacunary-depth-laws.md). It is a synthetic shared-tape model, not an estimate for actual prime gaps.

Let B be a power of two greater than the degree of the packet's test polynomial A. Write t=Bu+a with 0≤a<B, and (1+X)^a A=L+X^B R, both blocks of degree <B. Write s₂ for binary digit sum and wt for the number of nonzero coefficients. Then exactly

    wt((1+X)^t A)
      = 2^s₂(u) · wt(L+R)
        + 2^s₂(u+1) · |supp(L) ∩ supp(R)|.

Proof: in slot j of the small block the multiplier on the high variable Y=X^B is zero, 1, Y, or 1+Y. The first two single-term choices read the coefficient vector of (1+Y)^u or its translate, of weight 2^s₂(u). The last reads (1+Y)^(u+1), of weight 2^s₂(u+1). Different low slots are disjoint. A direct block-versus-full-polynomial replay checked 43,520 triples (B,t,A).

## The exhaustive limiting alternatives

Let t tend to infinity and pass to a subsequence converging digitwise (in the 2-adic integers). Write ρ=1−2p. The signed moment of any packet test A is ρ raised to the above weight. After further extraction all packet limits are of the following types.

1. **Finite offset with bounded number of high ones.** If the 2-adic limit is a nonnegative integer v and s₂(t)=s₂(v)+K is eventually constant, choose B>v+deg A. There is no spill and the moment is ρ^(2^K wt((1+X)^v A)). Thus the packet is the fixed depth-v Pascal filter on iid input with bias parameter (1−ρ^(2^K))/2. Here K≥1 since t→∞. The actual spacings of the high bits do not matter.
2. **Finite deficit with bounded number of carried ones.** If the limit is −d<0 and s₂(t+d)=K is eventually constant, take B>max(d,deg A). The low parameter is a=B−d. The XOR block L+R vanishes exactly if (1+X)^d divides A. When it does, both blocks are A/(1+X)^d, and the moment is ρ^(2^K wt(A/(1+X)^d)). Otherwise the first weight diverges and the moment goes to zero: s₂(t) diverges because its low digits converge to those of a negative integer. The limiting packet is therefore a fair initial register of d bits and independent order-d Pascal differences, with bias parameter (1−ρ^(2^K))/2.
3. **Fair limit.** For a nonnegative limit with unbounded s₂(t), or a negative integer limit with unbounded s₂(t+d), pass to a subsequence on which that count diverges; the formula makes every nontrivial moment vanish. If the 2-adic limit is not any ordinary integer, it has infinitely many ones and zeros. Choose B with top digit of the low block zero and B/2>deg A, so there is no spill. The first high digit count diverges, again giving independent fair bits.

These cases cover every sequence after extraction: finitely many binary ones give an ordinary nonnegative integer, eventually all ones give an ordinary negative integer, and otherwise both digit types recur. Integer digit counts can always be made constant or divergent on a subsequence. Conversely, every listed pair v,K or d,K is realized by taking u with K high ones and pushing them to infinity; the fair limit is realized by alternating long strings of bits in the 2-adic low registers. For example 3·2^k−2 has d=2 and K=2: its effective difference bit is the XOR of **four** biased inputs, while its initial two output bits are fair.

In the full tape no-ceiling limit, condition on the geometric run-output length J and average the corresponding all-zero packet probability. Uniform geometric tail truncation and the renewal sandwich from the linked note justify passing from finite packets to the cooling law. In particular the second family uses the earlier S_d formula with h replaced by (1−ρ^(2^K))/2. The first family uses the finite offset's Pascal filter, and the fair family recovers the single fair-run constant.
