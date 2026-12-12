# The exponential chart budget for copying a full tournament-tiling label

The [matrix-wire and joint-mark calculation](https://github.com/eliottcassidy2000/math/commit/ddd633198f8530aff80a24618cc26d60f9cac536) bounds the number of local charts needed to replace a true 64-address copy with a matrix contraction. [Nemenyi's exact asymptotic subrank](https://github.com/eliottcassidy2000/math/commit/bac5150dc5b624413d7ee38d7eedd19b2d8031b8) supplies the missing converse, including when the diagonal is forbidden.

For a fixed algebraic tensor T and a target copy C_M=Σ_(a=1)^M e_a⊗e_a⊗e_a, let K_r be the fewest local-linear images of T^⊗r that sum to C_M^⊗r. Use the same field in both. Suppose one cut of T has rank b and the asymptotic **monomial** subrank is b. Then
```
lim_(r→∞) K_r^(1/r) = max(1,M/b).
```
The same rate holds for Frobenius relative error ≤δ for each fixed δ<1 over C or R. This is an exact exponential count of charts; it makes no claim of an efficient circuit to find them or of a modular-error improvement.

The cut rank gives K_r b^r≥M^r for an exact sum. For approximation the flattened copy has M^r singular values one, whence K_r b^r≥(1−δ²)M^r. Conversely by asymptotic monomial subrank T^⊗r has a coordinate restriction to a copy of size q_r=b^(r−o(r)). Partition the M^r address words into groups of at most q_r, restrict to the appropriate number of channels in each group, and embed those local coordinates at all three sites. Summing the disjoint copies recovers the target exactly, using ceil(M^r/q_r) local images. The weights can all be taken 0 or 1 in the matrix examples below (the selected diagonal entries are already 1). No randomized averaging or division is needed.

* Full width-four multiplication has b=16. For completeness the support triples (i,j),(j,k),(k,i) are tight: the three integer weights i−Aj, Aj−A²k, A²k−i are injective in their respective pairs for A>8 and sum to zero. The uniform distribution has uniform one-site marginals, so the [tight-support subrank result of Strassen, as stated by Christandl–Vrana–Zuiddam](https://arxiv.org/abs/1709.07851) gives b=16 as the asymptotic monomial subrank.
* Width-four distinct-index multiplication (erase all diagonal slots) has b=12 by the same argument, using the uniform distribution on distinct i,j,k; each ordered pair occurs twice. Each cut has rank 12.
* For M=64, the **optimal exponential growth bases** are consequently 4 and 16/3, respectively. Erasing the diagonal increases the chart growth per tensor power by a factor 4/3. This certifies a trade-off for fixed tensors, not the global complexity exponent of matrix multiplication.

## Single-copy strict width four has only nine coordinate channels

As a finite saturation check, the monomial subrank of the strict width-four tensor is **9**, not 12. The nine triples in the following output are an induced matching, i.e. deleting all unused mode coordinates leaves only the nine chosen support triples. For the upper bound the complete search below exhausts 4,661 prefix states with its objective pruning. A selected triple may not reuse any of the three coordinates of an earlier selected one. A spurious support triple appearing in the union of their coordinate sets cannot be removed by extending the selection; it also cannot later be selected because its coordinates are already in use.

```js
const m = 4, t = []
for (let i = 0; i < m; i++) for (let j = 0; j < m; j++)
  for (let k = 0; k < m; k++) if (i !== j && j !== k && k !== i) t.push([i,j,k])
const edge = t.map(([i,j,k]) => [1 << (m*i+j), 1 << (m*j+k), 1 << (m*k+i)])
let best = [], nodes = 0
const selected = []
function scan(start, x, y, z) {
  nodes++
  if (selected.length > best.length) best = selected.map(i => t[i])
  for (let u = start; u < t.length; u++) {
    if (selected.length + t.length - u <= best.length) break
    const [a,b,c] = edge[u]
    if ((x&a) || (y&b) || (z&c)) continue
    const X=x|a, Y=y|b, Z=z|c
    let n=0
    for (const [d,e,f] of edge)
      if ((X&d) && (Y&e) && (Z&f) && ++n > selected.length+1) break
    if (n !== selected.length+1) continue
    selected.push(u); scan(u+1,X,Y,Z); selected.pop()
  }
}
scan(0,0,0,0)
if (nodes !== 4661 || best.length !== 9) throw new Error(JSON.stringify({nodes,best}))
console.log(best)
// [[0,1,2],[0,2,1],[1,0,2],[1,2,3],[1,3,0],
//  [2,1,3],[2,3,1],[3,0,1],[3,1,0]]
```

The nine-channel statement uses only coordinate deletion and rescaling, so the proof does not determine the unrestricted single-copy subrank. The asymptotic rates apply to unrestricted images too. The large-copy construction needs genuinely registered coordinates, not independent copies of an unmarked tournament; it gives no absolute arithmetic base or gluing across places.
