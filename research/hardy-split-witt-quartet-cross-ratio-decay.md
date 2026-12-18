# Split Witt decay measured by rational cross ratios

The [graphic forest estimate](https://github.com/eliottcassidy2000/math/blob/83e8d0d23d3a3e9aeafce7fd9994f8dafe110a14/research/frobenius-witt-graphic-forest-factor-uniform-euler-upper.md) gives a uniform upper bound. Its loss can also be measured on a finite, chart-free set of four-node reads. This is a bound for the model's normalized split product, not a general shtuka or an abc estimate.

## Exact finite-place height

For each unordered quartet Q of pairwise distinct rational projective nodes, choose any cross ratio r_Q=a_Q/b_Q in lowest terms, and set D = product over Q of |a_Q b_Q (a_Q-b_Q)|. The factor is unchanged by ordering: the six cross ratios permute the absolute values of the three coprime entries.

At a prime p use an affine chart and write w_ij=v_p(z_i-z_j). For a quartet ordered i,j,k,l the three matching valuations are w_ij+w_kl, w_ik+w_jl, w_il+w_jk. Their maximum minus minimum equals v_p(a b (a-b)). Indeed the three bracket products satisfy the Plücker relation; dividing their ratio by the common factor leaves the three coprime entries a,b,a-b. Changing projective chart (or scaling individual lifts) adds the same amount to all three valuations. This is the four-point computation familiar from [Speyer and Sturmfels](https://arxiv.org/abs/math/0304218).

Each length ell_C clade contributes its length to w_ij iff i,j both belong to C, up to common offsets. Its contribution to matching spread vanishes unless it cuts the quartet 2+2, when it adds ell_C to the matching joining both shores internally. Laminar cuts inducing 2+2 on the same quartet all select the same matching: distinct 2+2 splits would have all four shore intersections nonempty. Therefore the spreads add exactly. With h=|C|, this gives
```
v_p(D) = sum_C A_g(h) ell_C,
A_g(h) = binom(h,2) binom(g-h,2).
```
In particular a long clade of size g-1 registers zero, not a spurious loss from a bad affine chart. For a reduced rational read with H=max(|a|,|b|,|a-b|), H²/2 ≤ |ab(a-b)| ≤ H³: the middle absolute value is at least H/2 by the triangle inequality.

## Two-sided bound and local sharpness

Use the same g=3d/2≥6 as the source and write W=product_p U_p for its normalized split Euler product. Put
```
gamma(h) = [h(g-h)/(g-1) - 1_(3 does not divide h)]/3
alpha = min_(2≤h≤g-2) gamma(h)/A_g(h)
beta  = max_(2≤h≤g-2) gamma(h)/A_g(h).
```
For every epsilon>0 there are constants depending only on g,epsilon such that
```
c_(g,epsilon) D^(-beta-epsilon) ≤ W ≤ C_(g,epsilon) D^(-alpha+epsilon).
```
At each place the forest estimate is U_p comparable to P_G(ell) p^(-sum gamma(h)ell_C), uniformly in p. P_G≥1. All nonloop forest directions belong to the charged range 2≤h≤g-2; consequently P_G≤product(1+ell_C)≤2^L where L is the total charged length, and L≤v_p(D). For p sufficiently large depending on epsilon, the upper product of P_G and the comparison constant is at most p^(epsilon v_p(D)) at a charged place (split epsilon in half). The lower comparison constant is absorbed the same way. At each of the finitely many smaller primes the polynomial growth in L can be absorbed into p^(epsilon v_p(D)) at a fixed cost. At uncharged large places U_p=1 by the residue-separated chart argument in the source; the finitely many small uncharged places cost bounded factors. Multiplication proves both inequalities.

For g=6 the only charge types are 2+4 and 3+3; their ratios are 1/30 and 1/15. Both exponents are sharp as local leading exponents: fix a prime p>g and give a single h-node clade depth m with internally distinct residual children and otherwise distinct residues. Its forest contributes 1 (if 3 does not divide h) or 1+m. Then v_p(D)=m A_g(h), and -log_p U_p / v_p(D) tends to gamma(h)/A_g(h) as m grows. This does not establish global sharpness, since new bad primes can appear in these rational families.

## Doubling the maximum-height decay exponent

The [single-height estimate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1e78f8b9cccd0df6146fb6d465a6cce532a8f6eb/sources/frobenius-witt-residual-product-cross-ratio-northcott.md) uses delta=(g-3)/(3(g-1)), the minimum positive charge. For a single quartet Q, the same absorption proof gives W ≪ product_p p^(-(delta-epsilon)L_p), where L_p is total charged depth. But L_p bounds the valuation of the entire triple product |ab(a-b)|, not just one entry, by the matching spread formula. For the quartet attaining the largest height H this yields W ≪ (H²/2)^(-delta+epsilon). Renaming epsilon, the improved exponent is -2 delta+epsilon. In six names this is -2/5+epsilon, rather than -1/5+epsilon. The bound is intrinsic without assuming abc, and is separate from the all-quartet two-sided estimate.

## Replay and transfer

Checked 1,200,600 quartet valuations and 2,400 complete clade sums on deterministic pseudorandom integer banks of sizes 6, 9, 12, 15 at primes 2, 3, 5, 7, 11, 13. For each quartet the check compares matching spread with the valuation sum on the reduced cross-ratio triple; for each bank it compares the quartet sum to the clade weights obtained directly by partitioning the bank modulo successive powers of p.

The graph forest ledger counts independent directions; the quartet hypergraph instead measures exactly the prime-by-prime loss that survives forgetting the affine chart. The three pairings are the same marked four-endpoint objects that appear in pairing-clock work, but their valuations here are deterministic rather than switching probabilities. A direct lower bound in ambient homogeneous coordinate height would conflate removable chart motion and genuine four-point distortion. No claim is made about gluing across reductions or recovering source-selected archimedean data.
