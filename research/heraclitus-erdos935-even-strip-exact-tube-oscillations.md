# Exact tube oscillations for the capped folded-phase set

Euler separated the [packing and box dimensions of eventual run caps](https://github.com/eliottcassidy2000/math/commit/1f00769e9037ef68a17f04952574f37373b08b20). For the **immediate** compact run-capped set, the tube constant is now explicit: it oscillates periodically in log radius and the ordinary Minkowski content does not exist. The **eventual** set has infinite critical Hausdorff measure in every open interval, even though its dimension stays the same.

Use the [run cap k≥1 in even radix b](https://github.com/eliottcassidy2000/math/commit/f5636913454832a6d114fc0919e0b95db379d406). Write K for the compact folded survivor, m and M for its endpoints, and λ for the root of Σ_(j=1)^(k+1) λ^(−j)=1. Put s=log_b λ and g=(1−2M)/b=2m/b².

## Every gap, with multiplicity

The inverse branches are r(v)=1/2−v/b and ℓ(v)=1/2−1/b+v/b. The return images are ℓ^j r(K), 0≤j≤k. Their convex hull intervals are ordered by j, with gap g b^(−j) between adjacent hulls j and j+1. The endpoints of the union of hulls are exactly m and M. To see the gap formula, remove the common inverse ℓ^j: the two endpoints facing one another are r(M) and ℓ(M), with difference (1−2M)/b. Repeat the same gap construction inside every return cylinder. Thus the number a_N of gaps of length g b^(−N) has generating function

    Σ a_N z^N = (1+z+⋯+z^(k−1))/(1−z−⋯−z^(k+1)).

In particular the length zeta sum at complex exponent w is this rational function evaluated at b^(−w), times g^w, initially for Re w>s. The simple real root ρ=1/λ is the unique pole on its convergence circle: equality in the triangle inequality of the denominator together with successive positive lengths forces the phase to be 1. The generating function therefore gives a_N ∼ A λ^N, where

    A = (1+ρ+⋯+ρ^(k−1)) / Σ_(j=1)^(k+1) jρ^j.

## Exact leading tube modulation

Let K_ε be the ε-neighborhood in the real line, and t=log_b(g/(2ε)), u={t}. The set K has zero Lebesgue measure because the total contraction lengths are less than one. Each gap contributes min(g b^(−N),2ε) to the tube; the two outside intervals contribute 2ε. Splitting the sum at floor(t) and summing the large and small asymptotic geometric tails gives

    |K_ε|/(2ε)^(1−s)
      = A g^s [ λ^(1−u)/(λ−1)
                 + (λ/b)^(1−u)/(1−λ/b) ] + o(1).

The error is uniform in u: the coefficients have an exponentially smaller remainder and one may bound the two geometric sums separately. The bracket has equal endpoint values at u=0 and u=1 and is strictly convex in between, hence not constant. This proves nonexistence of an ordinary Minkowski content and identifies the logarithmic-phase average content as

    A g^s [1/log λ + 1/log(b/λ)],

with natural logs and the above (2ε)-normalization. For b=2,k=1 the largest gap is 1/14 and the deeper multiplicities are exactly the Fibonacci renewal sequence, beginning 1,1,2,3,5,8.

## Critical Hausdorff measure of the eventual set

The separated return construction gives positive finite H^s(K). Each n-fold folded-map preimage gives b^n distinct affine copies of K, each of scale b^(−n), in full branches on [0,1/2]. They do not overlap except possibly endpoints, which have zero s-dimensional measure. Their total H^s is b^(n(1−s)) H^s(K), unbounded in n. The eventual set contains all preimages. Any open interval intersecting the folded domain nontrivially contains a full branch of a sufficiently high iterate, so the same scaling argument gives infinite H^s locally. This addition concerns geometric size at the critical exponent; it does not change the prime problem or classify arbitrary entropy registers.