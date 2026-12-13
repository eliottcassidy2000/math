# A soft triangle cover strengthens the book-size barrier for #1033 and #600

**PROVED.** Let G have n vertices and more than n²/4 edges. Write S for its maximum triangle degree sum, b for its largest book, and put `S/n=3/2−3x`, `ε=b/n−1/6`. If x>0, then
```
ε ≥ 2x².
```
For `0<x≤1/1000` one has the stronger explicit bound `ε ≥ (15/7)x²/(1+x/7)`. As x tends to zero, the asymptotic coefficient is at least **24/11**, improving the prior **2/11** bound by a factor of twelve. This is a relation between the above-Mantel triangle-degree problem [#1033](https://www.erdosproblems.com/1033) and book size, not a resolution of [#600](https://www.erdosproblems.com/600) in its fixed-book regime.

## Source and change of move

The atlas's [Farey odd-link card](https://github.com/eliottcassidy2000/abstract-structures/blob/b916018d3755fd178a3e2aca99aec1d76159ef73/abstract-concepts/farey-odd-link-parity-two-fano-registers.md) separates local endpoint charges from a hard global condition. It suggests using the charge each vertex can actually contribute, instead of only using whether it lies in a hard hitting set. The [previous near-Mantel proof](https://github.com/eliottcassidy2000/math/blob/039270aca5921c2831aa3f9d7618b115bfb4ce38/research/erdos-1033-600-quadratic-book-degree-tradeoff.md) put all low-degree vertices in one set and bounded the triangle count by all the pages in the graph. The new move is to turn the same degree-sum condition into a *weighted cover of the triangles*, then budget the pages at each vertex.

## Shifted quadratic charging

Normalize the vertex deficit by `a_v=1/2−d(v)/n`, put `V=(1/n) sum a_v²`, and write `δ=m/n²−1/4>0`. The mean of a is −2δ. For each h≥0 attach the nonnegative weight `w_v=max(a_v+h,0)^2`. Every triangle has mean a at least x. By convexity,
```
sum of w over each triangle ≥ 3(x+h)².
```
If t_v counts triangles containing v then `2t_v=sum_{u~v} codeg(u,v)≤b d(v)`. Wherever w is nonzero the degree is at most `(1/2+h)n). With T the triangle count, summing the weighted inequality gives
```
3(x+h)² T ≤ sum_v w_v t_v
            ≤ (b n²/2)(1/2+h) [ V − 4hδ + h² ].
```
The second inequality also used `max(a+h,0)^2 ≤ (a+h)^2`. Independently, equation (8) of [Bollobás–Nikiforov, Books in graphs](https://arxiv.org/abs/math/0405080) gives
```
6 ε n T ≥ b n³ (V+δ).
```
Mantel's theorem makes T positive here and δ>0 makes V positive (also the mean deficit is nonzero). Dividing yields a usable one-parameter lower bound
```
ε ≥ (x+h)² (V+δ) / [ (1/2+h)(V−4hδ+h²) ].
```
It includes the actual edge surplus. Dropping the nonnegative improvements due to δ, the convenient choice `h=V/x` gives
```
ε ≥ 2(V+x²)/(1+2V/x).
```
At h=0 the one-parameter inequality already proves ε≥2x². The expression with h=V/x is increasing in V because x<1/2 (every triangle has positive degree sum). This proof does not need a stability theorem.

## Use the old stability result only to lower-bound V

For `0<x≤1/1000` and ε≤1/1000, the earlier bipartition argument shows that more than n/15 vertices have deficit at least x. If their fraction is θ, the positive deficits force the mean contribution of all other vertices down by at least θx. Therefore `V≥x² θ/(1−θ)≥x²/14`. Using monotonicity in the new bound gives `(15/7)x²/(1+x/7)`. When ε exceeds 1/1000 that stated numerical bound holds directly.

For a sequence with x→0, it suffices to examine subsequences with ε/x² bounded. On each, the book inequality and T≤bm/3 give V=O(x²), as in the earlier proof. Its asymptotic bipartition argument shows that for every fixed θ₀<1/12, eventually θ>θ₀. Thus `liminf V/x²≥1/11` and `V/x→0`, giving
```
liminf ε/x² ≥ 2(1+1/11) = 24/11.
```
The coefficient is a proved obstruction, not claimed optimal or matched by a construction. A next test is to exploit the additional information in the slacks: near equality must spend most of its charged triangle incidence on vertex-links whose pages nearly saturate b, and its triangle deficits must nearly equalize within each charged triangle. That is a more concrete target than only counting low vertices.
