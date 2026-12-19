# A single extra translation gives a linearly stable grid inverse

The [integer kink decoder](./absolute-shtuka-finite-grid-integer-kink-mobius-stability.md) handles all harmonics and gives an O(N²η) table error. On a known finite code interval 0,…,N, one additional translation of the reference removes every higher harmonic before inversion. It is allowed in the [finite pair setup](./absolute-shtuka-finite-pair-grid-lexicographic-joint-reconstruction.md), where the encoded difference can be translated by a known constant.

Let X take integer codes 0,…,N, and suppose its mean μ is known (for example from the marginals of a mixed-radix code). Set D=T+X with T=N+3. For j from −1 through N+1 take width δ_j=T+j. Since 2δ_j>T+N, the normalized grid energy only sees its first hinge:

    R(δ_j)=T+μ+2G(j),    G(j)=E[(X−j)_+].

In particular G(−1)=μ+1, G(0)=μ, and G(N)=G(N+1)=0. Read only j=1,…,N−1. The exact pointwise inverse at every cell is

    P(X=j)=G(j−1)−2G(j)+G(j+1),      0≤j≤N.

Thus the total is **N−1 exact reads** with known mean, optimal when the only trusted linear data are normalization and mean. If each normalized energy has absolute error ≤η, every mass has absolute error ≤2η, and the total absolute table error is at most **2(N−1)η** by summing the absolute stencil coefficients columnwise. There is no sequential error propagation or divisor-sum inversion. If the mean is not given, one additional read at δ_N supplies it; the same finite-difference formula still gives O(Nη) error. Extra marginal information can reduce the number of required reads via [the marginal-complex inverse](./littlewood-absolute-shtuka-finite-grid-marginal-complex-sharp-budget.md), but the linear stability theorem here is for the full interior bank.

The exact lower bound is dimension: probabilities with a fixed interior mean have affine dimension N−1, and a sufficiently small perturbation in the joint kernel of any shorter exact read transcript preserves it, also under adaptive choice. For this fixed bank, the order of the error is sharp: perturb the interior G(j) by alternating ±η/2 and set the outside and endpoint perturbations to zero. Applying the stencil preserves total mass and mean, while changing Θ(N) cells by order η. Center the two opposite perturbations at a strictly positive probability vector; for η sufficiently small relative to its least mass both tables are valid and their energy transcripts share a common η-rounded report. This is a stability statement about reconstructing an existing finite law, not a compatibility result for partially specified charts.
