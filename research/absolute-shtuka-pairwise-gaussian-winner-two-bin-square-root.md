# Two ordered high bins improve the pairwise-Gaussian winner constant

The [one-bin square-root construction](./absolute-shtuka-pairwise-gaussian-winner-square-root-sharp-order.md) gives liminf √n times the largest named winning quota at least 1/2, with all Gaussian pairs independent. Two high bins, using **opposite covariance directions**, improve the lower constant to **1/√2**. The exact leading constant remains open.

For k≥2 take m=2k² rivals and one marked score U, initially in uniform coordinates. Partition (0,1) into a low interval of size 1−2q, a middle-high interval B₂ of size q, and the highest interval B₁ of size q, with q=1/(2k). Let (K₁,K₂) count the rivals in the two marked bins. U is uniform. Draw counts by the following rule:
```
U low:  (k,k).
U in B₁: (0,2k) or (2k,0), each with probability 1/2.
U in B₂: (0,0) or (2k,2k), each with probability (1−1/k)/2;
         (k,k) with the remaining probability 1/k.
```
All counts fit into the m rivals, even when k=2. Given the counts, choose the two labelled bin subsets uniformly among disjoint subsets of those sizes. Given bin assignments and U, give each rival an independent uniform position in its assigned interval.

## Pairwise independence is exact, including the negative covariance

For each value of U the two count means are k. Thus a given rival has conditional bin probabilities (q,q,1−2q), and its conditional complete score law is uniform regardless of U. For two rival labels the unconditional count variances required for independent bin labels are both `m q(1−q)=k−1/2`, and their cross-covariance is `−m q²=−1/2`. The top-bin shocks contribute along (1,−1) with covariance multiplier q k²; the middle shocks contribute along (1,1) with multiplier q k²(1−1/k). Their sum gives exactly the required matrix:
```
Var K₁ = Var K₂ = q k²(2−1/k) = k−1/2,
Cov(K₁,K₂) = −q k²/k = −1/2.
```
Together with the means this gives the correct factorial second moments for same-bin pairs and the correct cross moment for different-bin pairs. The low-bin counts are m−K₁−K₂, so their corresponding moments agree too. Exchangeability of the assignments then proves independence of the bin labels of any two named rivals. Independent positions inside the bins lift it to full independent uniform pair laws. Applying the common Gaussian quantile map preserves the order and produces the exact pairwise Gaussian setting.

## Two different win mechanisms on the same board

On B₁, the marked score wins whenever K₁=0, even if K₂ is large. On B₂ it wins whenever K₁=K₂=0. These two disjoint routes give
```
Pr(U wins) ≥ q/2 + q(1−1/k)/2 = (2−1/k)/(4k).
```
Since the total number of columns is 2k²+1, the asymptotic lower constant is 1/√2. To cover every intermediate column count, construct at the next such size and discard extra rivals; the score cannot lose wins by removing rivals and every remaining pair law is unchanged. The earlier 2/√n upper bound still applies. The construction does not give the optimal constant or claim a common higher-order Gaussian law.

The [hidden top-order Gaussian height](./absolute-shtuka-gaussian-full-lower-marginals-parity-height-gap.md) keeps all proper marginals, a stronger condition than the pair constraints used here. The [primewise layer simplex](./absolute-shtuka-fractional-layer-prime-simplex-obstruction.md) also uses one conditional assignment with multiple routes, but here the two routes must cancel the cross-covariance rather than share a total-price simplex. The [tournament quota Laplacian](./absolute-shtuka-source-entropy-boundary-activation-coefficient.md) prices a local transport response, not these fixed pair laws.
