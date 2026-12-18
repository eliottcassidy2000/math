# First 25: Farey determinant seams and square-sum ports

The two 25 badges in the supplied Farey-style picture lie near 2 and −2/3. These cusps are related by the integer reflection x→−x/(x+1). What transfers exactly is the determinant and the Eisenstein norm, not the badge label. The cusp 2/1 and its image −2/3 have primitive norm 7, and their determinant has absolute value 8.

## A ternary triangle in the Farey chart

For a primitive column (a,b), let Q=a²+ab+b². The charge Q is preserved by swapping a and b and by (a,b)→(−a,a+b); hence their group preserves Farey adjacency |det|=1 and fixes all determinant magnitudes. This group is S₃: equivalently it permutes (a,b,−a−b) after a common sign if necessary. In projective coordinates each generic orbit has six vertices, split into two triples by even and odd permutations. These are two abstract triangles, not necessarily Farey triangles. Within either triple all determinant magnitudes are Q, since det((a,b),(−b,a+b))=Q and this rotation has projective order three.

For a>b>0, the remaining nine pairs across the two triangles occur in three matchings. Their magnitudes (three pairs per matching) are

    U=a²−b²,   V=b(2a+b),   W=a(a+2b).

Thus W=U+V and U²+UV+V²=Q². The same three pair readings satisfy an additive law and a square-norm law; this is an exact hexagonal-lattice analogue of the old Pythagorean and pair-filter constructions. No count has been inferred by matching integers alone.

Primitive shells through 25:
    
| Q | Positive representative or boundary | Within each triple | Three cross-read weights |
|---|---|---|---|
| 1 | (1,0) | 1 | orbit collapses to 3 |
| 3 | (1,1) | 3 | orbit collapses to 3 |
| 7 | (2,1) | 7 | 3,5,8 |
| 13 | (3,1) | 13 | 7,8,15 |
| 19 | (3,2) | 19 | 5,16,21 |
| 21 | (4,1) | 21 | 9,15,24 |

To see completeness, use sign and permutation to choose a≥b≥0 and gcd=1; the norm bound implies a≤5. The other occupied shells through 25 are precisely 4,9,12,16,25, all imprimitive, coming from scaled boundary columns. The remaining 14 labels (2,5,6,8,10,11,14,15,17,18,20,22,23,24) are not norms in this box at all. In particular 25 can sit on the drawing but cannot be a primitive cusp norm: reducing Q modulo 5 forces a and b divisible by 5 if 5 divides Q. So 25's two occurrences are not extra primitive axes. The entries 13,19 and 21 are doing literal arithmetic work even if their treatment as other archive labels remains only an echo.

## A second exact seam, now on the square-sum graph

Continue the earlier 15–18 node-to-edge switch in a different direction: let G_n join distinct 1≤i,j≤n when i+j is a square. Up to reversal, there is one spanning path at each of n=1,15,16,17, three at 23, ten at 25, and zero at all other n≤25. These are undirected path counts, not Chan–Pak tournament values.

At 23 the three pairs of possible endpoints are (2,18), (9,18), (18,22). For old vertices a,b let C(a,b) count unordered partitions of G_23 into two spanning paths, with a and b in different components and marked as endpoints (a singleton is allowed). Path orientation is fixed by those marks. Then
     
    C(1,12)=0,    C(1,11)=4,    C(12,11)=6.

Adding only 24 exposes the ports {1,12}, with no old full path ending there. If 24 is internal one needs C(1,12), so the path count goes to zero. Adding 25 exposes {11,24}. Every successful path uses 24–25 internally on the connecting chain: if that edge is omitted, deleting the endpoint 25 would give a path on G_24; if present but the chain ends at 24 or 25, deleting its new vertices needs an old endpoint in {1,11,12}. Both are impossible. The only remaining chains are 1–24–25–11 and 12–24–25–11, giving the sharp split 4+6=10. Notice the two reflections from the first two square labels on the first branch compose to translation by 49−25=24 (and both odd squares satisfy 1 mod 24). On the second branch the translation is 49−36=13. These are signed affine receipts for the actual labelled paths.

The construction is a two-component gluing test: an endpoint census alone would reject both new paths, while a scalar two-path total would miss which ports can join. A directed version uses the ordered end/start matrix of spanning two-path covers, so it can be taken back to the Chan–Pak insertion problem without identifying undirected path parity with Rédei parity.

## Exact finite replay

```javascript
const sq=[4,9,16,25,36,49], report=[];
for(let n=1;n<=25;n++){
 let A=Array.from({length:n+1},(_,x)=>sq.map(s=>s-x).filter(y=>y>=1&&y<=n&&y!==x));
 let paths=[];function dfs(x,mask,p){if(p.length===n){if(p[0]<x||n===1)paths.push(p);return;}for(const y of A[x])if(!(mask&(1<<y)))dfs(y,mask|(1<<y),[...p,y]);}
 for(let x=1;x<=n;x++)dfs(x,1<<x,[x]);
 report.push({n,count:paths.length,paths,neighbors:A[n]});
}
const counts = report.map(x=>x.count);
if (counts.join() !== [1,...Array(13).fill(0),1,1,1,...Array(5).fill(0),3,0,10].join()) throw Error(counts);
const old = 23, full = (1<<(old+1))-2;
const adj = Array.from({length:old+1},(_,x)=>sq.map(s=>s-x).filter(y=>1<=y&&y<=old&&y!==x));
function C(a,b) {
  let count = 0;
  function right(x, seen) {
    if(seen===full) { count++; return; }
    for(const y of adj[x]) if(!(seen&(1<<y))) right(y,seen|(1<<y));
  }
  function left(x, seen) {
    right(b,seen|(1<<b));
    for(const y of adj[x]) if(y!==b&&!(seen&(1<<y))) left(y,seen|(1<<y));
  }
  left(a,1<<a); return count;
}
if ([C(1,12),C(1,11),C(12,11)].join() !== "0,4,6") throw Error("port census");
```

## Carry budget for the Rule 90 projection

[Hardy’s parent-split filter](https://github.com/eliottcassidy2000/numerology/blob/ad625185ee630bee58e992165cc0922357c1e8d2/atlases/first-25-farey-parents-square-sums-rule90.md) keeps a square-sum edge (x,y) only when x&y=0 (and the parent split is primitive). [The endpoint obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/9ea560a54f966c1240d3c5055649918b33eebd2c/abstract-concepts/square-sum-first-25-endpoint-atlas-forced-seam.md) already forces one missing edge. The full loss is sharp: 20 omitted edges must be restored for even one Hamilton path, and 22 must be restored to have a witness on both old-port branches using one fixed bank. The path census gives the following dropped-edge counts: 20 on three paths and 21 on seven. Comparing the 4×6 cross-branch pairs proves the second minimum; witnesses are these two routes:

```
3–22–14–2–23–13–12–4–21–15–10–6–19–17–8–1–24–25–11–5–20–16–9–7–18
4–21–15–10–6–19–17–8–1–3–22–14–2–23–13–12–24–25–11–5–20–16–9–7–18
```
Both paths together need 22 omitted edges. Across the ten paths there are 27 distinct omitted edges in total. The primitive restriction creates no additional loss on these ten compared with the bit test alone. This is an exact example in which a filter preserves a literal 9–16 Farey mark but cannot carry even one spanning witness without a substantial correction.
