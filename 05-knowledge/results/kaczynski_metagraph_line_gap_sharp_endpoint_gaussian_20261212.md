# Sharp metagraph line-gap law: two endpoints, scale n^(-3/2)

[Hadamard's marked-spine argument](./hadamard_metagraph_line_gap_walsh_even_paths_20261212.md) shows that neighboring heights are more similar than independently sampled tournament heights. Here is the sharp scale, limiting law, and constant for the same sampling: fix the directed spine 1→2→...→n, sample every chord fairly, and reverse just the chords to obtain T'. Put Y(T)=H(T)/(n!/2^(n−1)). Then
```
n^(3/2) (Y(T)−Y(T')) -> N(0,32),
E|Y(T)−Y(T')| ~ 8/(sqrt(pi) n^(3/2)).
```
The signed gap is asymptotically independent of the line's centered height at the ordinary n^(-1/2) scale. The statements are for actual labeled tiling lines with their multiplicity.

## The quadratic endpoint signal

Write c_v for the outgoing-minus-incoming score contributed only by chords. The fixed spine scores are 1 at vertex 1, −1 at n, and zero elsewhere. The exact degree-two term of Y is
```
[n(n−1)−sum_v (spine_score_v+c_v)^2]/[n(n−1)].
```
Hence the quadratic difference is −4(c_1−c_n)/[n(n−1)]. It is a sum of 2(n−3) independent signed fair chord variables and one shared endpoint chord with coefficient 2, multiplied by −4/[n(n−1)]. The ordinary bounded-summand CLT gives the claimed Gaussian once the remainder is shown to be smaller.

## A conditional count for the fourth and sixth degrees

Use the [even-path Walsh rule](./kaczynski_hamilton_path_even_forest_walsh_spectrum_20261212.md). A surviving forest with 2r edges and b nontrivial components has coefficient of magnitude O_r(n^(-2r)). In the difference across a marked line it survives only if it has an odd number k of spine edges (equivalently an odd number of chord edges). Split those forests further by a, the number of components consisting wholly of spine edges.

For fixed r,k,b,a, there are O_r(n^(2r+b−k)) possible labeled forests: first choose which edges of a fixed forest shape are spine bonds, then assigning successive spine labels along these bonds uses only 2r+b−k free starts, up to a constant number of directions. Conversely a prescribed chord set has only O_r(n^a) completions of this type. Each all-spine component chooses one start; every other selected spine edge lies within at most 2r positions of a chord endpoint. Apply Cauchy–Schwarz to the sum of completions of a chord monomial, then use orthogonality on the fair-chord cube. Its group's squared L² contribution is
```
O_r(n^(a+b−k−2r)).
```
Because every all-spine component uses at least two edges and a chord-bearing component uses the remaining odd spine parity, a≤(k−1)/2. Also b≤r. This makes every r=3 term O(n^(-4)), as well as every r=2 term except b=2,k=1,a=0.

In that one exception, the chord set consists of one two-edge path and one isolated chord. The isolated chord must attach to a fresh vertex by a single spine edge to make its own even path. For either endpoint of that chord, if both spine neighbors are outside all five already used vertices, the two candidate attachments cancel: one points into the endpoint and one out, with identical coefficient magnitude. An endpoint at the end of the line or a consecutive pair among the five used vertices is necessary to obstruct that cancellation. This restricts to O(n^4) chord sets, each with O(1) completions and coefficient O(n^(-4)). Thus their squared L² contribution is again O(n^(-4)). The entire fourth- and sixth-degree errors are O(n^(-2)) in conditional L².

## All remaining levels and the joint limit

The uniform-tournament remainder from degree eight onward has relative squared norm O(n^(-4)): truncate the exact weight formula at r=4 and use its factorial tail bound. This is enough **even after conditioning on the marked spine**. For any relabel-invariant f, expectation in the marked tiling law is E_uniform[Y f] by summing the n! possible marked spines. The degree-tail remainder is invariant (relabeling permutes and signs Walsh coordinates without changing degree); Cauchy–Schwarz gives its conditional L¹ norm O(n^(-2)). The reversed endpoint has the same marked-law marginal. Therefore
```
Y(T)−Y(T') = −4(c_1−c_n)/[n(n−1)] + O_(L¹)(n^(-2)).
```
The endpoint term at scale n^(3/2) converges to N(0,32) and is uniformly integrable by its bounded second moment. This proves both the CLT and the absolute-gap constant.

For independence from the centered height, at the height's scale sqrt(n/2) it suffices to use its quadratic term (the remaining conditional L¹ norm is O(n^(-1)) by the same size-bias argument). Drop all quadratic wedges touching a chord incident on vertex 1 or n, and all wedges using a spine edge. The random deleted chord-only wedges number O(n²); their L² effect is O(n^(-1)). The mixed spine wedges give linear terms with bounded multiplicity per chord (each endpoint has at most two spine neighbors), likewise O(n^(-1)) in L², and pairs of spine edges contribute a deterministic O(n^(-1)). The remaining quadratic statistic is independent of both endpoint chord scores, and has the same asymptotic N(0,1) law as the uniform-tournament quadratic statistic by coupling and the same wedge bound. Thus sqrt(n/2)((Y(T)+Y(T'))/2−1) and n^(3/2)(Y(T)−Y(T')) converge jointly to independent N(0,1) and N(0,32).

Three archive routes: [the centered apex slice variance](https://github.com/eliottcassidy2000/math/commit/06d7fa4679026c0b962bc3d572fa825d8944d21c) suggested separating score from seam; [the carousel second/third moment dichotomy](./kaczynski_carousel_paley_second_third_moment_dichotomy_20261212.md) suggested checking which degree survives after the geometry is imposed; [the old Hamilton chord-necklace view](https://github.com/eliottcassidy2000/math/commit/109d8615a4791e8c6d23baf650754de7f11e7e57) suggested treating the path endpoints as marks rather than averaging out the spine first.
