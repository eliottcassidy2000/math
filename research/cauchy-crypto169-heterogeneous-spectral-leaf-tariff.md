# Crypto 000169: heterogeneous spectral leaf tariff and dyadic parity saturation

Read [README, formula.tex, cost.tex and the Khrapchenko proof in notice.tex](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000169-frege-superquadratic-lower-bound). The seven-table cylinder uses N=m^7 and an m^(1/8) nonlocal-line budget; this note concerns the local spectral inequality only, not that power or a full proof audit.

## Weighted two-sided coupling theorem

Let (X,Y) have any finite joint distribution with positive marginals μ,ν on their supports. For Boolean leaf functions h_i on the two alphabets, suppose Pr[h_i(X)≠h_i(Y)|X]≤a_i and Pr[h_i(X)≠h_i(Y)|Y]≤b_i pointwise. For any De Morgan formula F (NOT, AND, OR, with repeated leaf occurrences allowed), its forward flip probability η(X)=Pr[F(X)≠F(Y)|X] obeys

    E η(X)^2 ≤ Σ_{leaf occurrences i} a_i b_i.

The reverse version holds too. This replaces the common worst-case product tariff and the factor 2 in the source's rectangle proof. Write K_xy=Pr(X=x,Y=y)/sqrt(μ_x ν_y) and K_F=K masked to F(X)≠F(Y). For a leaf, weighted Schur/Cauchy–Schwarz gives ||K_h||²≤a_i b_i: each conditional normalized row/column bound is tested on sqrt(ν), sqrt(μ), respectively. For example |(K_h v)_x|²≤a_i sqrt(μ_x) times the appropriately weighted sum of |v_y|²; summation gives a_i b_i||v||².

Induct on F. The two opposite-output blocks of K_F use disjoint rows and columns, so its norm is their maximum. For AND, in the block with F(X)=1,F(Y)=0, partition the columns by the first child false at Y. The rows have both children true. Each resulting matrix is a submatrix of the respective child's disagreement matrix. A horizontal concatenation has squared norm at most the sum of its block squared norms (apply Cauchy–Schwarz to the disjoint input subvectors). In the opposite block partition rows; OR follows by complementing both children and the parent. NOT leaves K_F unchanged. Induction establishes ||K_F||²≤Σ a_i b_i. Finally K_F sqrt(ν)=sqrt(μ)η, proving the claim. No independence of X,Y is required. Crucially, this proof does not extend to XOR as a unit-cost connective.

The lower-bound source's parameters a=1/N, b=(21μ+2)/N apply to elementary leaves, so the constant in that step can be one rather than two, with actual per-bucket conditional bounds when available. No change to the superquadratic exponent follows.

## Exact dyadic parity bridge

Let X be uniform on the binary cube and Y obtained by flipping coordinate i with probability p_i>0, Σp_i=1. For parity η=1, each occurrence of coordinate i costs p_i². If a formula uses ℓ_i occurrences, every probability vector p thus satisfies Σℓ_i p_i²≥1. Equivalently, Σ1/ℓ_i≤1 (minimize the quadratic over p, or use Cauchy–Schwarz). This is a reciprocal-capacity necessary condition directly linking formula trees to a code Kraft inequality.

If p_i=2^(−d_i) with integer depths and Σp_i=1, choose a full prefix tree at those depths. Compute parity recursively by two-input XOR expanded into De Morgan gates, duplicating both input formulas. Coordinate i occurs exactly 2^d_i times. Its total weighted cost is Σ2^d_i p_i²=1, so the lower bound is sharp among all formulas, not merely recursive parity trees. For arbitrary p, Shannon depths ceil(log₂1/p_i) supply a prefix tree (contract unused unary nodes), giving total cost <2, so the ideal cost is always between 1 and 2. For n=1 use depth zero and cost one.

The optimal recursive parity tree under general positive weights w_i=p_i² is the exponential Huffman tree: insert all w_i, repeatedly merge the two least as 2(w_i+w_j). Exchange assigns the two least weights to a sibling pair at maximum depth; shrinking those siblings to a parent gives the recurrence and induction. For non-dyadic p this is an upper bound for general De Morgan formulas, not a claim of their exact optimum. Exhaustive subset-partition DP against the greedy merge on all vectors of length 2..6 with square weights {1,4,9,16,25}: 19525 exact agreements.

## Fresh archive crosswalk

* [March Paley QR-character interaction eigenvector](https://github.com/eliottcassidy2000/math/commit/f078059a8a78f92dc62ad382c968200dc1cebf4b): one distinguished invariant mode can certify equality; here the normalized all-ones leaf vector is an exact parity mode, rather than assuming that an arbitrary tournament observable attains its operator norm.
* [Capped binomial Huffman costs](https://github.com/eliottcassidy2000/math/commit/c1928e1aa8710af0e34f8e9ef9a968f55bb3903c): ordinary depth-weighted cost is replaced by the duplication cost 2^depth. The same exchange proof holds but the merge changes from addition to twice addition.
* [Fourteen-vertex local Schur barrier for Moore57](https://github.com/eliottcassidy2000/math/commit/77f8c9894397c9860cc289c6e95c06ed8ef91131): local matrix bounds must be assembled with controlled overlap. Disjoint row/column partitions are the exact enabling property here; arbitrary overlapping Moore blocks need not obey this sum bound.
* Peer [optimal parity banks and Dirichlet minor enumeration](https://github.com/eliottcassidy2000/math/commit/1963bb60b5eee78b1ffe8e23f0f8685c7a2511e6) separates necessary weighted path inequalities from enumeration of actual banks. Here the reciprocal criterion is necessary in every formula, and dyadic prefix construction saturates it in a specified class.

No claim to improve the source exponent or settle any complexity conjecture.
