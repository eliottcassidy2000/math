# A Fourier gate for bipartite triangle selectors on ternary boards

Riemann's [81-vertex plane-table obstruction](https://github.com/eliottcassidy2000/math/blob/84f2e168e6152d3323487f9965a0e90198926a3b/05-knowledge/results/riemann_erdos151_ternary_81_no_bipartite_selector_20261212.md) already rules out a bipartite triangle selector on the connected degree-16 ternary board. In fact the pure lines alone obstruct it. The proof uses only four direction relations, without search over vertex colors.

## Line averages give a projective hyperplane test

Let V = F₃^r, N = 3^r, and S be d distinct projective directions. Join two vertices if their difference is a nonzero vector in one of these directions. Let f: V → {−1,+1} encode a cut, and let M count all monochromatic affine S-lines, each counted once. Write w(k) = |f̂(k)|² with the Fourier transform normalized by 1/N, so Σ_k w(k) = 1. Let m(k) be the number of directions of S killed by k.

For each s, averaging f over the three positions on an s-line is orthogonal projection onto the Fourier modes k with k·s = 0. Its square is 1 on a monochrome line and 1/9 on every other line. Summing over directions gives the exact identity

    Σ_k w(k) m(k) = d/9 + 8M/(3N).

Let h = min_{k ≠ 0} m(k). Since m(0)=d and N is odd, w(0) ≥ 1/N². Consequently

    24M/N ≥ 9h − d + 9(d−h)/N².

**In particular, for 1 ≤ d ≤ 9, the following are equivalent:** a bipartite subgraph hits every triangle; some two-coloring splits every pure line; some projective hyperplane avoids S (that is, k·s ≠ 0 for all s for some nonzero k); the Cayley graph is 3-colorable. To see the only difficult implication, if all pure lines split and h ≥ 1, the inequality is impossible even at d=9 (the constant mode makes it strict). In the other direction use the three values of k·x as a proper coloring, then merge two of the classes into one side of a cut. Every triangle uses all three classes, so the crossing edges hit it. This applies to triangle selectors; to deduce anything about maximal cliques directly one must also check which cliques are maximal. It does not claim that general triangle-free selectors are bipartite.

This dictionary transfers precisely the squared projection onto a hyperplane of characters, not arbitrary matrix identities. For a general odd prime p the same projection is onto k·s=0, but a split p-point line can have several absolute signed sums; the exact two-level conversion to monochrome counts is special to p=3 (or to a constrained palette of signed sums).

## The degree-16 board

Use S = {1,3,4,9,10,27,30,37} in base 3, least significant coordinate first. A hypothetical avoiding k has four nonzero coordinates. The relations 4=1+3, 10=1+9, 30=3+27 force their corresponding coordinates equal: in F₃ two nonzero scalars have nonzero sum exactly when equal. The last direction 37=1+9+27 then evaluates to zero. Thus h≥1. The inequality gives M≥4; there are 216 pure lines. In particular every cut misses at least four triangles even if permitted arbitrarily many crossing edges.

The blocking set is inclusion-minimal. In the order of S above, character indices 39,47,50,31,49,13,53,40 vanish on exactly their respective directions. Removing any one whole direction therefore yields a proper three-coloring and a bipartite triangle selector. The same characters give cuts on the original board with exactly 27 monochromatic **pure** lines, since only the killed direction has any. This does not count mixed triangles.

Equivalently, in [Gauss's signed four-cycle coordinates](https://github.com/eliottcassidy2000/math/blob/9c126c4044376076c3848c83b011e13fd17fbcd8/05-knowledge/results/gauss_erdos151_ternary_relation_planes_cartesian_grid_20261212.md), a nonzero phase on each step requires k_i = ε_i k_{i+1}. The product of the signs is therefore the exact criterion not just for a linear phase (as in [Euler’s comparison](https://github.com/eliottcassidy2000/math/blob/ae0319423107c293122a168a7c76a59a1308654e/05-knowledge/results/euler_erdos151_unicyclic_exact_phase_and_weighted_spectrum_20261212.md)), but for *any* vertex cut that splits the pure lines. A negative sign product cannot be fixed by abandoning linear phases. The same conclusion applies to any signed cycle on independent axes with at most four axes (so there are at most eight directions), as long as the axes and private diagonals represent distinct projective directions.

## Exact replay

```js
function audit(){
 const P=[1,3,4,9,10,27,30,37], V=Array.from({length:81},(_,x)=>Array.from({length:4},(_,i)=>Math.floor(x/3**i)%3));
 const dot=(x,y)=>V[x].reduce((z,a,i)=>z+a*V[y][i],0)%3;
 const masks=V.map((_,k)=>P.reduce((s,a,i)=>s|((dot(k,a)===0?1:0)<<i),0));
 const cnt=Array(9).fill(0),min=[];
 for(const m of masks)cnt[m.toString(2).replace(/0/g,"").length]++;
 for(let t=1;t<256;t++)if(masks.every(m=>m&t)&&P.every((_,i)=>!(t>>i&1)||masks.some(m=>!(m&(t^(1<<i))))))min.push(P.filter((_,i)=>t>>i&1));
 return {cnt,min,unique:P.map((_,i)=>masks.flatMap((m,k)=>m===1<<i?[k]:[]))};
}
const z=audit();
if(JSON.stringify(z.cnt)!=="[0,16,24,24,8,8,0,0,1]" ||
   JSON.stringify(z.min)!=="[[1,3,4,9,10,27,30,37]]")
 throw Error(JSON.stringify(z));
console.log(z);
```

The separate [red-budget sieve](https://github.com/eliottcassidy2000/math/blob/f66f414f689a8a22fa03ae80a245a1cffb943dd6/05-knowledge/results/euclid_erdos151_connected_ternary_220_untouched_plane_sieve_20261212.md) optimizes a triangle-free edge coloring, not a cut; this Fourier theorem does not raise the unrestricted 221 lower bound from [Gauss’s completion proof](https://github.com/eliottcassidy2000/math/blob/060b3f07ec5f9e36d27e0c65cdfc590cded02152/05-knowledge/results/gauss_erdos151_ternary_220_exclusion_minimum_plane_completions_20261212.md).
