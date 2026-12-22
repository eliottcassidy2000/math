# Dual dyadic/ternary fractals containing every hypothetical positive Collatz cycle extremum

2026-12-22. The result is unconditional as a necessary condition on nontrivial positive cycles; it does NOT prove the cycles exist or exclude all of them. Connects the physical inverse-height charge with the prior 1/8 wedge, inverse-tree Moran growth and the first-hit ballot address work.

## One common directed budget on two opposite extrema

Work on the accelerated map of positive odd integers. All odd vertices ≤B=10,000,000 reach 1 by the exact integer replay in [the path charge certificate](https://github.com/eliottcassidy2000/math/commit/8d614c5a8334651d9b21633b1425960b1b6e292d). Hence every odd vertex in a hypothetical nontrivial positive cycle exceeds B. Put c=317/200=1.585. The strict inequality

    3(1+1/(3B)) < 2^c

is certified without logarithms by 2^317(3B)^200 > [3(3B+1)]^200 (integer cross multiplication). This lies above log₂3 but below the information coverage threshold 1.641794....

Let m and M be respectively the smallest and largest ODD vertex of such a cycle. Follow the cycle forwards from m through j odd steps, with exponent sum L_j. Then

    x_j/m = (3^j/2^L_j) Π_(i<j)(1+1/(3x_i)) ≥ 1.

Since every x_i>B, this implies L_j<cj. Follow the same cycle backwards from M through j odd inverse blocks, with sum L'_j and predecessor y_j. Then

    y_j/M = (2^L'_j/3^j) Π_(i≤j)(1+1/(3y_i))^(-1) ≤ 1,

so again L'_j<cj. These inequalities hold at EVERY j, even beyond the cycle length. They are the same strict slope-ballot requirement applied in opposite time directions to the two physical extrema. In particular M≡2 mod3, since the first reverse exponent must be one, and M≡1 mod4 since its first forward odd step must have at least two halvings. Hence M≡5 mod12. The minimum m≡3 mod4 because its first forward exponent is one.

## Compact sets of possible extremes and counting

Let E_3 be the set of 3-adic unit addresses admitting a legal reverse word of h odds with each prefix L_j<cj for every h (words may depend on h). Each exponent composition of total L determines exactly one address mod 3^h. Therefore at depth h there are at most binom(floor(ch),h) cylinders. The admissible cylinder unions are nested; their intersection E_3 is compact. Every positive cycle maximum lies in it. Its Hausdorff dimension in the 3-adic metric is at most

    β₃ = f(c)/log 3 = 0.9499895495...,
    f(c)=c log c−(c−1)log(c−1).

Proof: Stirling bounds the number of radius 3^-h cylinders by O(h^-1/2 exp(h f(c))). For any s>β₃ the sum of their s-powers of diameters tends to zero. Choosing 3^h comparable to X shows that the number of possible maximum integers ≤X is O(X^β₃ / sqrt(log X)).

Dually, let E_2 be the set of 2-adic addresses admitting a forward parity cylinder satisfying the same prefix budget for all h. Each composition of total L determines at most ONE dyadic cylinder mod 2^L (the final odd-bit requirement can only reduce it). At a fixed level K=floor(ch), count the number of dyadic subcells by

    Σ_(h≤L≤K) binom(L−1,h−1) 2^(K−L).

Successive ratios toward smaller L are 2(L−h)/(L−1), bounded strictly below 1 for large h because c<2. Thus the sum is O(binom(K,h)) and the same nested-cylinder proof gives

    β₂ = f(c)/(c log 2) = 0.9499670738....

Every positive cycle minimum belongs to E_2; the count of possible minimum integers ≤X, hence also the number of distinct nontrivial cycles whose minimum is ≤X, is O(X^β₂ / sqrt(log X)). No assertion that these upper bounds are sharp. This is a genuine dyadic/ternary pair of strict subdimension-one candidate sets, produced by the same named exponent word budget rather than numerical analogy. In the limit c→log₂3 the two displayed exponents tend to the same H₂(log₃2). The verified B is finite; taking that limit would require stronger cutoff input, not an unproved assumption.

## Exact reverse-prefix-ballot replay (not the forward-ballot endpoint table)

Enumerated the prefix legal words for c=317/200 through h=19. At depth j carry the endpoint class r mod 3^j and its current reverse value v when evaluated at this actual representative, total exponent L. If the endpoint is lifted to r+d3^j, the current predecessor is v+d2^L. For a new exponent a, exactly one d∈{0,1,2} makes 2^a(v+d2^L)−1 divisible by3. Update the class and value by that actual equation and retain only L+a<c(j+1). Distinct words can give the same class, so count a set at each level.

|h|strict cost cap|words|distinct maximum-candidate classes|
|---:|---:|---:|---:|
|1|1|1|1|
|2|3|2|2|
|3|4|3|3|
|4|6|7|6|
|5|7|12|10|
|6|9|30|22|
|7|11|85|50|
|8|12|173|104|
|9|14|476|254|
|10|15|961|538|
|11|17|2652|1302|
|12|19|8045|3202|
|13|20|17637|7553|
|14|22|51033|19206|
|15|23|108950|44732|
|16|25|312455|113034|
|17|26|663535|262243|
|18|28|1900470|660954|
|19|30|5936673|1693714|

For h=19 there are 1,693,714 classes among 774,840,978 units (0.218589%). These classes are a necessary residue screen, not actual cycles. The mod-4 maximum mark gives an additional independent filter on integer representatives.

Replay (all integer values exact within Number bounds at H=19):

    let H=19,cap=Array.from({length:H+1},(_,j)=>Math.floor((317*j-1)/200));
    let m=Array.from({length:H+1},(_,j)=>3**j),p2=Array.from({length:cap[H]+1},(_,j)=>2**j);
    let sets=Array.from({length:H+1},()=>new Set()),words=Array(H+1).fill(0);
    function walk(j,L,r,v){
      if(j){sets[j].add(r);words[j]++}
      if(j===H)return;
      for(let a=1;L+a<=cap[j+1];a++){
        let pa=p2[a],d=0;
        while((pa*(v+p2[L]*d)-1)%3!==0)d++;
        if(d>=3)throw Error("no lift");
        walk(j+1,L+a,r+d*m[j],(pa*(v+p2[L]*d)-1)/3)
      }
    }
    walk(0,0,0,0);
    if(sets[19].size!==1693714||words[19]!==5936673)throw Error("replay");

## Relation to all-depth physical optimization and the archives

The all-depth two-extra-halving result of [Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/337fa2eacbc1aa8bc2b573a50012e9c4047bbe85/frontier/collatz-physical-minimum-two-extra-halvings.md) handles simple reverse paths. A repeated vertex on a reverse path forces the target onto a positive cycle, since forward odd images are unique (possibly with a final partial halving). Consequently any obstruction from repeated paths to unconditional all-depth physical optimization would belong to a cycle whose extrema lie in the two fractals just described. This does not identify every periodic target itself with one of the extrema.

Archive routes:
- [Moran function of the inverse tree, families of 27](https://github.com/eliottcassidy2000/math/commit/806f0d3b321807422205a9ec042ac6d616a098a1): here a word-growth dimension constrains potential actual extrema at BOTH radix scales.
- [Alexander horned spheres and ordered tournament loop towers](https://github.com/eliottcassidy2000/math/commit/2448e9a1cb8fcb2f5d054b2ae888d3c56147d310): retain the nested cylinders as named positions, not merely an unmarked limit or volume.
- [Physical inverse height adaptive fibers](https://github.com/eliottcassidy2000/math/commit/a00e92698bda7211663e12cc0954e5331f64ddc2): affine correction on physical orbit values is what fixes the necessary ballot seam.
- [Odd Zeckendorf wrap and fixed-cycle extrema](https://github.com/eliottcassidy2000/math/commit/890aacf3ed81cf2da17c461462b16cd5d7727a94): the extreme values on one cycle give genuinely different observation directions.
- [Collatz critical first-drop necklace](https://github.com/eliottcassidy2000/abstract-structures/blob/b6ff656a319b6290f96b5567b7839311a64eea1c/frontier/collatz-first-drop-critical-word-and-ternary-necklaces.md): closing an actual cycle gives a pair of all-depth strict cumulative inequalities rather than a single finite first-drop event.

The new proof target is to use that the two extremal addresses are on ONE actual closed trajectory. Independent small-dimensional covers do not alone exclude even one cycle.
