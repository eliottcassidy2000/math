# At large fixed-viewpoint width, the color carrier is almost always prime again

Let k≥2 be fixed and put q=2^k. In the [fixed-viewpoint prime-clock limit](https://github.com/eliottcassidy2000/math/blob/080b61e4476d9f881fc04d14610d16ea33b3bd9b/research/a000568-fixed-vertex-prime-clock-limit-color-carrier.md), first send the rotating prime p to infinity. If a is the remaining fixed-board width and P_(a,k) the limiting prime probability, then as a grows,

    1−P_(a,k) = [binom(a,2)+a]/q ·2^(−a+2) + (2/q)^a
                + O_q(a⁴2^(−2a)).

Thus the early nonmonotonic probabilities are followed by convergence back to one. Three potentially leading defects are distinct: a same-color indistinguishable pair, a special-color source or sink, and all fixed vertices having uniform colors.

## Counting directly on the colored carrier

Every fixed vertex has a uniform color in [q], and every internal edge is a fair independent orientation. A module of size b wholly in that board requires identical colors and uniform arrows to each exterior fixed vertex. A specified set therefore succeeds with probability q^(1−b)·2^(-(b−1)(a−b)). For b=2, the sum is binom(a,2)/q ·2^(−a+2). For 3≤b≤a−2 the total is O(a³·2^(−2a)), by the same quadratic-loss sum as for [ordinary tournaments](https://github.com/eliottcassidy2000/math/blob/2b7c62062ed54a6b950d39ad090ed26aae501302/research/euler-a000568-prime-deficit-two-local-defects.md). For b=a−1,a the color condition bounds the total by O_q(a·q^(−a)·2^(-a+2)+q^(−a)), inside the error as q≥4.

A module containing all rotating shores is determined by the set of h≥1 exterior fixed vertices. Each exterior vertex must have a uniform color (probability 2/q) and orient its a−h edges to the included fixed vertices in that specified sense. For a given exterior set this is (2/q)^h·2^(-h(a−h)). For h=1 the sum is a/q ·2^(−a+2). For 2≤h≤a−2, the factor 2^(-h(a−h)) and the binomial sum give O(a²2^(−2a)); for h=a−1 the extra (2/q)^(a−1) gains at least one more power of 2 per vertex and makes the contribution O(a2^(−2a)). For h=a the event is all colors uniform, of probability (2/q)^a. At q=4 this contributes 2^(−a), so it must be retained separately.

Two different leading pair-module events impose two independent orientation conditions at each undesignated vertex. The same holds for two distinct leading source/sink events, or a leading event of each kind, even when the source/sink is on the marked pair. Their aggregated intersection cost is O(a⁴2^(−2a)). For the all-uniform event, intersecting with one leading event imposes, independently, its orientation conditions; summing costs O(a²·(2/q)^a 2^(−a)), again inside the error.

The final sharp form, with the full special color boundary retained, is therefore

    1−P_(a,k) = [binom(a,2)+a]/q ·2^(−a+2) + (2/q)^a
                + O_q(a⁴2^(−2a)).

In particular q=4 gives an extra additive constant at the 2^(−a) scale which is absent from that scale for all k≥3. It is the event that the entire rotating board is invisible as a module, not a source or sink on the small carrier. The order of limits matters: this is a statement about the exact color model obtained after p tends to infinity, not an automatic uniform error bound when a and p grow together.
