# Opposite-star geodesics are exactly shifted staircase tableaux

This answers the all-order question left by [Euclid's geodesic counts](https://github.com/eliottcassidy2000/abstract-structures/blob/77cb7f8114fb33bb5ee01f236c1f150aafa5b3a5/abstract-concepts/permutation-ledger-diameter-geodesic-counts.md). For n≥4, set m=n−1. Between the original opposite ordered stars, the shortest paths are exactly the linear extensions of the shifted staircase on cells 0≤r≤c<m ordered coordinatewise. The entire shortest-path interval is its order-ideal lattice. The path counts at n=4,5,6,7,8,9 are **2, 12, 286, 33,592, 23,178,480, 108,995,910,720**; the interval has 2^m vertices (the shifted diagram's ideals are strict partitions with largest part ≤m).

## Every shortest path is monotone on marks

Use the [killed-minimum marks](https://github.com/eliottcassidy2000/math/blob/05ad3da500debd6afc1a8a9e16cdd1b5a36b4b8e/research/gauss-permutation-ledger-sharp-diameter-all-orders.md). The source gives mark j to edge 0j; the target gives it to (j−1)m. Put I=binom(m,2). A geodesic of length I+m uses either I increasing priority swaps and m replacements, or I increasing priority swaps, one neutral priority swap, and m−1 replacements. In the latter case the common bridge 0m cannot be removed, and every intermediate edge lies in the union of the two stars. The neutral swap must retag 0m from m to 1; all increasing swaps preserve edge marks.

That neutral swap necessarily starts with the marks m,1. In the prefix before these two steps, the three blocks involved have minima 0,1,m. The m-block is the singleton {m}. Since all physical edges are incident to 0 or m, the block with minimum 1, avoiding both 0 and m, is the singleton {1}. To keep the word m,1 when the edges exchange order, the second edge must kill m when applied first and must originally attach the block with minimum 1. It is therefore 1m. It then carries m forever: no neutral swaps remain and every introduced target edge must stay under the minimum replacement budget. But 1m has target mark 2, not m when m≥3. This excludes the neutral case.

Thus every mark j gets exactly one replacement R_j from 0j to (j−1)m, since every source pair differs from its target *at the same mark*. Each i<j crosses exactly once, in the increasing adjacent swap S_(i,j).

## Why the staircase relations are exact

At R_j for j<m, the target endpoint m must be in the current component with minimum j (the other endpoint j−1 is smaller). In a block avoiding 0 the only edges are from the star at m; thus, to have both j and m, the edge jm must already be present. That is the replacement at mark j+1. Hence the replacements descend in j. Also, for successive marks i,j=i+1, R_j needs the still-original edge 0i in its prefix, so S_(i,j) must occur after R_j. More explicitly, the source edge at i has not been replaced yet, and i belongs to the 0 block at R_j, which requires 0i in the prefix (the m block is separate). Conversely R_i requires the mark-j bridge im to be in its prefix, so S_(i,j) occurs before R_i.

Induct on j−i: take i<k<j with the shorter bounds already known. They imply S_(k,j)<R_k<S_(i,k). Projecting an increasing sequence of adjacent crossings to the three named marks, the only two possible orders are S_(i,k), S_(i,j), S_(k,j) and its reverse. So S_(k,j)<S_(i,j)<S_(i,k), proving both R_j<S_(i,j)<R_i and the same-row/same-column staircase ordering. Assign R_j to cell (m−j,m−j) and S_(i,j) to (m−j,m−i).

Conversely take any linear extension. At S_(i,j) the two marks are adjacent and in increasing order: a third mark between i and j numerically has already crossed j but not i, and marks outside the numerical interval are either still before both or already after crossing both (apply the three-mark relations). At R_j, j has crossed every larger mark and no smaller mark, so it is the last current priority. The prefix consists of the converted bridges with marks >j, joining {j,…,m}, and the original bridges with marks <j, joining {0,…,j−1}. Both edges for R_j bridge the same two blocks. Thus every operation prescribed by the extension exists. The resulting ordered tree records precisely the replacements already made (one former or latter pair at each mark) and crossings already made (the inversions). Distinct ideals cannot collapse to the same vertex, completing the interval claim.

A short exact replay of the counts:
```js
function staircase(m){
 const cells=[];for(let r=0;r<m;r++)for(let c=r;c<m;c++)cells.push([r,c]);
 const pre=cells.map(([r,c])=>cells.reduce((v,[a,b],j)=>
   a<=r&&b<=c&&(a<r||b<c)?v|1n<<BigInt(j):v,0n));
 const full=(1n<<BigInt(cells.length))-1n,M=new Map([[full,1n]]);
 function f(S){if(M.has(S))return M.get(S);let z=0n;
   pre.forEach((p,j)=>{const b=1n<<BigInt(j);if(!(S&b)&&(S&p)===p)z+=f(S|b);});
   M.set(S,z);return z;}
 const count=f(0n);return [String(count),M.size];
}
if([3,4,5,6,7,8].map(m=>staircase(m)[0]).join()!=="2,12,286,33592,23178480,108995910720")
 throw Error("staircase replay");
```

This is the specific opposite-star witness, not the edge-disjoint witness with many more shortest paths. Compare [Riemann's flag witness](https://github.com/eliottcassidy2000/abstract-structures/blob/a3882a36e7464751adb2b104259a44eb79fdc45a/abstract-concepts/permutation-fence-ledger-exact-diameter.md), [Kaczynski's local mark-word bias](https://github.com/eliottcassidy2000/math/blob/803f4eda7f559ab9799c02db3efa80f38068fa36/research/gilbreath-ledger-minimum-mark-word-local-bias.md), and [Shannon's descending-word fiber](https://github.com/eliottcassidy2000/math/blob/5b2235985063f90cb0c72b83a2f9b4ffad3d11fd/research/shannon-permutation-ledger-descending-minimum-word-exact-fiber.md). The shifted Young diagram here counts routes between named ledgers; it is not an unmarked inventory or a prime test.
