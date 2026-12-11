# A many-cut obstruction for signed tree tensors at every fixed sum multiplicity

2026-12-11. **PROVED, for arbitrary leaf order on trivalent tree tensor networks.** Fix an integer base b≥2 and an integer R≥1. Let A be a family of n-digit words whose integer sums have at most R ordered representations, with |A|≥b^(n/2−o(n)). Let T be its real membership tensor. For any fixed η<1, every (real or complex) signed tree tensor network W on any trivalent leaf tree of the n digit sites, with
```
||T−W||² ≤ η |A|,
```
has maximum bond dimension exp(Ω_(b,R,η)(n)). The norm is Euclidean on tensor entries. The statement is a representation obstruction, not a bound for arbitrary circuits or a solution of Erdős #40.

This combines [Hadamard's signed cut bound and the multiplicity-four obstruction to a single cut](hadamard_erdos40_robust_digit_cut_rank_and_tree_tensor_20261211.md) with [Euler's contiguous many-block tensor-train argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796999437074319). Contiguous fibers cannot be used on an arbitrary leaf tree. Instead, cut the tree into small components and use dyadic rectangles: any rectangle large enough to see the target scale must have many exponentially large factors, regardless of their digit positions.

## A large product box has exponentially small target density

Put k=1+floor(log₂ R); hence 2^k>R. Partition the digit sites into f≤K pieces of at most n/(8k) sites, where K is any fixed bound on the number of pieces. Consider a product box B=∏ B_i on those pieces.

If |B|≥b^(n/3), at least k pieces satisfy |B_i|≥b^(n/(12K)). Otherwise the base-b logarithm of |B| is at most (k−1)n/(8k)+n/12<n/3. Fix the coordinates in all the other pieces. In the k large pieces, the target fiber contains no fully occupied box consisting of two distinct choices in each coordinate. Indeed its 2^k complementary ordered corner pairs all sum to the same integer: each pair uses one of each choice on each piece. The contribution of the other digits is fixed. Carrying does not change that identity.

Let δ be the target density in this fiber. Draw two independent uniform choices in each of the k large factors. Repeated Jensen gives probability at least δ^(2^k) that all 2^k corners are in the fiber. For completeness, let Q_j be the expectation of the corner-product after the first j variables have been doubled and the others still sampled singly. On doubling variable j, condition on all other choices: the resulting conditional expectation is the square of the previous conditional mean. Jensen gives Q_j≥Q_(j−1)^2 from Q_0=δ. The occupied-cube event requires at least one repeated choice, which has probability at most k b^(−n/(12K)). Thus δ≤(k b^(−n/(12K)))^(1/2^k), uniformly in the fixed coordinates. Averaging gives the same bound for the full box.

## From flat boxes to signed product correlations

Normalize the target, t=T/sqrt(|A|). For the unit flat vector on any box B the inner product with t is |A∩B|/sqrt(|A||B|). For |B|<b^(n/3) this is at most sqrt(|B|/|A|)≤b^(−n/12+o(n)); for large B it is at most sqrt(|A∩B|/|B|), exponentially small by the previous step.

Now consider an arbitrary unit product vector u=⊗ u_i. We may upper bound correlation by the product of the coordinatewise absolute values. In each factor discard amplitudes below b^(−2n). This changes the product vector by at most f b^(−3n/2) in norm by telescoping, because a factor has at most b^n entries and all factor norms are at most 1. Partition the rest of each factor into O_b(n) dyadic amplitude bins. On a bin B_i all amplitudes are at most 2/sqrt(|B_i|), by comparison with its least amplitude and the unit norm. Thus each product of bins contributes at most 2^f times the flat-box bound. There are O_b(n)^f such products. For fixed K this proves
```
sup_(unit product u) |<t,u>| ≤ b^(−γ n+o(n)),
γ = min(1/12, 1/(24K 2^k)) > 0 .
```
In particular this does not require positive entries in the network. Taking absolute values is only a bound on a single product correlation, not an operation on the network tensor.

## Cut the tree, then project onto its component spaces

Let M=floor(n/(8k)). Root the trivalent tree at a leaf so each vertex has at most two children. Sweep bottom-up, cutting below the parent whenever a retained rooted component reaches ceil(M/2) digit leaves. Each such component has at most M leaves, since its children had strictly fewer than ceil(M/2) when they were retained. The final root component also has at most M leaves. The number c of cut edges is at most n/ceil(M/2); in particular c+1≤K=32k+2 for large n. Ignore leafless pieces when considering the output tensor.

Each remaining component with d_i cut boundaries contributes a linear subspace of its physical tensor space of dimension at most D^(d_i), where D is the maximum bond dimension: contract the component once at each tuple of fixed boundary indices. The full W lies in the tensor product V of these spaces, whose dimension is at most D^(2c). This remains true with leafless components, which only contribute scalar factors indexed by their boundaries. Orthogonal projection P_V must retain at least 1−η of the squared norm of t. On the other hand V has an orthonormal basis of product vectors, so the correlation bound gives
```
1−η ≤ ||P_V t||² ≤ D^(2c) b^(−2γ n+o(n)).
```
This forces exponential D. The argument also works for any network geometry admitting O(1) edge cuts into components with at most n/(8k) physical sites. One middle flattening need not have large rank, even at R=4; the joint product-space bound is the operative invariant here.

## Boolean cube check

For all 256 subsets of a binary three-cube, the exact integer test below verifies the repeated Jensen bound on the cube probability.

```js
for(let mask=0;mask<256;mask++){
  let n=0,hits=0;
  for(let u=0;u<8;u++) n+=(mask>>u)&1;
  for(let x=0;x<8;x++)for(let y=0;y<8;y++){
    let good=1;
    for(let w=0;w<8;w++)good&=(mask>>((x&w)|(y&(7^w))))&1;
    hits+=good;
  }
  if(BigInt(hits)*8n**8n<64n*BigInt(n)**8n)throw Error(mask);
}
```
