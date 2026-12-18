# Multiple dyadic witnesses: exact multiway cut and sharp dense correction

**PROVED** in the fixed named four-block model, retaining the original witness. Distances are physical edge flips modulo global complement. Let k be the even number of blocks and let r≥2 be fixed. The cost C_r of reaching at least 2^(r−1) inequivalent witnesses (modulo inversion) is exactly four times the minimum weight of a partition into r nonempty parts. The weights are the [two independent failed parity equalities per block pair](https://github.com/eliottcassidy2000/math/blob/3c2cc1d11066ac7cad38a794b97e8eb3148f2bf5/research/hardy-dyadic-four-block-witness-robustness-mincut.md). This extends the two-part case, rather than changing the witness group.

Conditional on the original turn being a witness, the weights are independent Binomial(2,1/2) across block pairs. As k tends to infinity along even integers, with probability tending to one **every** optimal partition has r−1 singleton parts. Moreover,
```
C_r = 4(r−1)k − (4(r−1)+o_P(1)) sqrt(k log k).
```
The square-root improvement over the cost of isolating preselected blocks comes from choosing the lightest blocks, not from dividing the large component.

## Exact partition identity

The positive-weight graph is the graph of block pairs whose turn directions must agree. With c components it supports 2^(c−1) choices up to inversion, by the [component law](https://github.com/eliottcassidy2000/math/blob/7f9a6e310470eac4f8bbdfbcd74ffb16814277d5/research/project-zeros-dyadic-seam-four-block-witness-random-graph.md). To obtain at least r components, merge any excess parts into r parts for the lower bound. Every pair across parts must have both failed equalities repaired; this requires four physical flips per unit of its weight, in distinct edge orbits. Conversely repair exactly those cross pairs in a minimum r-part partition, leaving all within-part data unchanged. This gives at least r components and matches the lower bound.

## Optimal partitions isolate r−1 blocks with high probability

The partition isolating any r−1 fixed labels has weight at most (r−1+1/4)k with probability tending to one, by concentration of its finitely many local degrees. For a competing partition let the largest part have size k−s; then s≥r−1 and k−s≥k/r. The cut of this part alone has mean s(k−s). If r≤s≤4r², the mean is at least rk−O_r(1), so a Chernoff bound and a union bound over at most k^s choices rule out weight ≤(r−1+1/4)k. If s>4r², that threshold is less than half the mean s(k−s)≥sk/r, so the failure probability per choice is exp(−Ω_r(sk)). Summing over s and at most k^s choices still tends to zero. Thus s=r−1 and all remaining parts are singletons.

## Extreme local degrees and the second term

Write D_i for the weighted degrees, and D_(1)≤⋯≤D_(k) for their ordered values. An r−1 singleton set S has cut weight Σ_(i∈S) D_i−Σ_({i,j}⊂S)w_ij: internal pairs are counted once, not twice. Its optimal cut therefore differs from Σ_(i≤r−1)D_(i) by at most 2 binom(r−1,2).

For each fixed c>0 let u_c=floor(k−1−c sqrt(k log k)). The binomial degree satisfies Pr(D_i≤u_c)=k^(−c²+o(1)). For clarity, this follows from Stirling at the endpoint for N=2(k−1): the point mass is k^(−1/2−c²+o(1)), and there are order sqrt(k/log k) consecutive terms below the endpoint within a fixed factor of it, by the ratio of successive binomial coefficients. The upper bound follows from the exponential-moment bound exp(−2(k−1−u_c)²/N). The same argument shows any fixed shift of the threshold changes the tail by a factor 1+o(1), since any fixed number of endpoint masses is negligible compared with that window. This applies also to the binomial with two fewer trials.

For c>1 a union bound excludes any such low degree. For c<1, the number of degrees below the threshold has diverging mean. Two degrees share only w_ij; conditional on this common weight their remaining contributions are independent Binomial(2(k−2),1/2). The fixed-shift estimate gives joint probability (1+o(1)) times the product, uniformly in the pair, so the number has variance little-o of its squared mean. Hence at least r−1 such low degrees exist with probability tending to one. Squeezing with c=1±ε proves the displayed second term. This does not optimize a simultaneous change of the named four-block partition.
