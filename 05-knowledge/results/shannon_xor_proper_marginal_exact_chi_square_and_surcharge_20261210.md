# Hidden XOR coordination: exact quadratic cost and the price of invisibility

This refines [the proper-layer projection repair](https://github.com/eliottcassidy2000/math/commit/f3ba2281d6804809ac2cae191d65b1dc07dce0ae) and [the original pair construction](https://github.com/eliottcassidy2000/math/tree/02f635b9de547520965945cbdafe2a5f3f632416/05-knowledge/results/hamilton_xor_uniform_proper_subset_independence_20261210). We prescribe the output law of common-phase XOR while retaining the full size-vector law and the exact independent conditional law of every proper set of layers. All claims are about common-phase masks, not the general Hamilton spectrum.

Let P be the baseline: a random size vector S, and, conditional on S, independent uniform subsets X_i of their specified sizes, i=1,…,B. Assume a fixed total parity. Translate each odd-cardinality layer by the same fixed odd mask, so Y_i belongs to the even subgroup G and the output W=⊕Y_i is a fixed translation of the physical XOR. Let ν be its baseline law and μ a target. For each nontrivial character χ of G define
    λ_(i,S)(χ)=E_P[χ(Y_i)|S],
    ψ_χ=∏_i (χ(Y_i)−λ_(i,S)(χ)),      d_χ=μ̂(χ)−ν̂(χ).
Define the finite symmetric Gram matrix
    T_(η,χ)=E_S ∏_i [λ_(i,S)(ηχ)−λ_(i,S)(η)λ_(i,S)(χ)].
If T is invertible and the following density is nonnegative, the **exact minimum chi-square cost** is
    min χ²(Q||P)=d^T T^−1 d,       dQ/dP=1+Σ_χ (T^−1 d)_χ ψ_χ.
This formula retains all proper conditional marginals. It is a finite global moment answer, not merely an upper bound.

## Why it is exact

Write a candidate density as 1+f. Invisibility to every proper subset is precisely the statement that f belongs to the pure B-way conditional interaction space: its conditional expectation given S and any B−1 masks vanishes. The conditional orthogonal projection of χ(W)=∏χ(Y_i) onto this space is ψ_χ, by expanding the product into centered factors and using conditional independence. Thus the output constraints are E_P[f ψ_χ]=d_χ. The minimum norm element under these inner-product constraints is their Gram inverse combination; any other feasible f differs by a vector orthogonal to the combination. This gives the formula, and positivity turns the minimum norm into an actual probability distribution.

For later use suppose the optimal correction f_* is small in sup norm, ε=||f_*||_∞. Then
    min D_KL(Q||P)= (1/2)||f_*||_2² [1+O(ε)].
The upper bound follows by Taylor expansion for f_*. For the lower bound, use the entropy variational inequality with test function f_* itself. Every feasible Q has E_Q f_*=||f_*||_2² by the projection identity and E_P f_*=0. Also log E_P exp(f_*)=(1/2)||f_*||_2²+O(ε||f_*||_2²). This controls the actual optimizer without assuming it is pointwise small.

## Exact correction of a whole output or a single rare word

For fixed B≥3 with every size within C√h of half filling, ||T−I||_1 and ||T−I||_2 are o(1), uniformly over size-vector laws (conditional independence at fixed sizes is the only independence assumption). Thus **any** output target with ||d||_1=o(1) has an exact invisible repair, with entropy (1+o(1))D_KL(μ||ν).

Here are the uniform estimates. At weights j≤δh the Krawtchouk generating polynomial factors as (1−z²)^min(n,h−n)(1±z)^|h−2n|. Cauchy's inequality with radius √(j/h), followed by division by binom(h,j)≥(h/j)^j, bounds |λ(j)| by (C_1√(j/h))^j. For δh≤j≤h/2, radius √(j/(h−j)) instead gives exp(−h H(j/h)/2+O(√h+log h)), with H the binary natural-log entropy. Choose the representative of each character of smaller weight. It follows, splitting the low range at √h if desired, that each slice uniformly satisfies
    max_(χ≠1)|λ(χ)|=O(h^−1/2),     Σ_(χ≠1)|λ(χ)|^B=O(h^(1−B/2)).
Indeed multiply by binom(h,j)≤(eh/j)^j within the low range, and choose δ small enough; the high range then decays exponentially since B>2. Shifting a parity coset changes character signs only.

On the diagonal the Gram entry differs from one by O(1/h). Off the diagonal, Hölder gives a column-sum bound O(h^(1−B/2)): for fixed χ, each of the B factors can be bounded in the ℓ^B norm over η≠χ by a constant times (Σ_(ξ≠1)|λ_i(ξ)|^B)^(1/B), by the triangle inequality and multiplication by χ. Expecting over S preserves the bound. Symmetry handles the ℓ² norm. Also the baseline output satisfies ||ν/U−1||_∞=O(h^(1−B/2)) by Hölder applied to its characteristic coefficients. Therefore f_* has sup norm O(||d||_1), so it is a genuine positive correction for large h, and the quadratic formula and Taylor estimate compare to output entropy through Parseval.

For example, prescribe that a specified parity-compatible word w occur at its uniform probability, and otherwise retain the baseline conditional distribution of W given W≠w. Then ||d||_1≤2|G|·|ν(w)−U(w)|=o(1), uniformly over marked words. The exact proper-marginal correction to this one word therefore costs asymptotically the **Bernoulli** divergence of its target and baseline probabilities; if the probabilities already agree the price is zero. This is a protected-marginal version of the rare-return repair, valid even for nonzero words and conditional on the whole size vector.

## The smaller entropy surcharge for full invisibility at exact half filling

At fixed half filling in every layer, B≥5 fixed, let μ=U. Beyond the known leading entropy 1/(4h^(2B−2)), the demand that *all* proper layers remain independent carries a definite smaller cost:
    min_invisible D_KL(Q||P) − D_KL(U||ν) ∼ B/(4h^(2B)).
Indeed d=−b with b_χ=λ(χ)^B. The exact half-fill coefficients are zero at odd weight and
    λ_(2j)=(−1)^j binom(h/2,j)/binom(h,2j)
up to the fixed coset sign. Vandermonde gives binom(h/2,j)²≤binom(h,2j). Summing the resulting powers (geometric up to weight h/4, exponentially small farther) gives Σ_(χ≠1)|λ(χ)|^B=O(h^(2−B)), sup |λ|=O(h^−1), and ||b||²∼(1/2)h^(2−2B) from weight two. The same column estimate for the Gram off-diagonal is now O(h^(2−B))=o(h^−2). The diagonal entries are (1−λ(χ)²)^B. Expanding the inverse gives
    b^T T^−1 b = ||b||² + (B+o(1))h^−2 ||b||².
All modes except weight two are negligible in the diagonal correction, and T−I has norm O(h^−2). The baseline output's sup perturbation and the optimal coupling's sup correction are both O(h^(2−B))=o(h^−2). Consequently the entropy-vs-quadratic errors on both sides are o(h^(−2B)). Dividing the quadratic difference by two proves the stated surcharge. This extra cost separates the invisible repair from unconstrained exact output uniformity even though their leading costs agree.

## Small exact check

At h=6, B=3, fixed half filling and uniform target, the representative degree-two block has 15 characters. Undo the common coset signs. In each row the diagonal, eight overlapping-pair entries, and six disjoint-pair entries sum to (24³+8(−6)³+6·4³)/25³=12480/15625. The right hand side is constant with absolute value 1/125, so the exact minimum chi-square cost is 15/12480=1/832. A direct tuple replay confirms positivity in this example; across (h,B)=(6,3),(6,4),(8,3) it checked 511,000 tuples.
