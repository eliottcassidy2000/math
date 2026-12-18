# Sharp Hamming-radius threshold for sparse complementary joins

The [one-block sparse join bound](https://github.com/eliottcassidy2000/math/blob/d949658ca9948dd473bddd92527587cfd479d9db/research/sparse-complementary-join-positive-defect-comparison.md) extends to exactly s simultaneous block substitutions. For r blocks and 1≤s≤r, a sparse cover of cost 2k+d can miss a full-product support by at most

    (r−s) floor(d/(2s)).

This is sharp for every nonnegative integral d at the **cover** level, not necessarily at the minimum cost of a given sparse bank. In particular, if a sparse optimum has defect at most 2s−1, the same cover is full-product feasible and the two optimum costs agree. One can choose the installed radius based on the defect budget one wants to preserve.

Each block's local family is closed under complement within its disjoint probe block. Choose one base support per block. Install every full-product support differing from the base in at most s blocks, and their complements. No weights or support choices need to be identical across blocks.

## Integer bound

Let H=k+a be the base weight, so 0≤a≤d. Write h_i for the base weight in block i and m_i for the minimum local weight. The nonnegative integers u_i=h_i−m_i give the possible loss from replacing base supports by their local minima. The sum of the s largest u_i is at most a, since that particular s-block replacement is installed. Therefore each later u_i is at most floor(a/s), and

    k−Σ m_i = Σ u_i−a ≤ (r−s) floor(a/s).

Apply the same reasoning to the complementary base, which has weight k+d−a and also has every s-block replacement installed, because each local family is complement-closed. The full-product minimum is the same. Thus the deficit is also at most (r−s) floor((d−a)/s). The smaller of the two floors is at most floor(d/(2s)). This proves the claim, including d odd. It uses the integer order statistic, not just averaging the block losses.

## Sharpness at any defect

Put a=floor(d/2)=s b+c with 0≤c<s. Give block 1 downward deviation b+c and all other blocks downward deviation b; call these w_i. Choose any integer h_i>w_i. For each block use four coordinates with assigned multiplicities

    (0, h_i, h_i−w_i, w_i).

Use the base {1,2}, the alternative {1,3}, and both complements. Their weights are h_i, h_i−w_i, h_i, h_i+w_i respectively. If d is odd, add one unit to coordinate 4 in one block; this changes neither its base nor its minimum, and increases its maximum by one. Let H=Σ h_i and k=H−a, taking the h_i large enough that k≥0. The base total is H, and the overall cost is 2H+(d mod 2)=2k+d.

Any s-block replacement takes away at most a, since the largest s downward deviations sum to a. Any such replacement adds at most a+(d mod 2), by the same bound plus the possible added unit. Thus every installed support and its complement weighs at least k. The full-product minimum, however, is H−(r b+c), giving a shortfall precisely (r−s)b. In particular the first possible failure for s<r is at defect 2s.

For a target preserving all covers of defect ≤D, radius floor(D/2)+1 suffices, capped at the full radius r; the example shows lower radii can fail. The storage tradeoff is that installed supports are indexed by subsets of at most s blocks rather than by the entire Cartesian product. This is a repeatable singleton multicover result, not a fixed cyclic offset construction.
