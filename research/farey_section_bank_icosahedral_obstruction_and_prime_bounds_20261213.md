# The icosahedral obstruction and the next Farey comparison banks

Start from the atlas [mod-seven bank](https://github.com/eliottcassidy2000/abstract-structures/commit/3f83fc31188d5941b9164e4b30acbf82c123ca0b), [F₉ bank](https://github.com/eliottcassidy2000/abstract-structures/commit/7ec4a39369c41c91ebfbb956d5e7fa71023177f0) and [second-moment bound](https://github.com/eliottcassidy2000/abstract-structures/commit/f7e34dd7fb8a88c755a105ee43c7a3ab2f85e251). A bank is a collection of sections of the determinant cover in which a comparison is retained only if some single section has both selected marks adjacent.

## Mod five: two sections always miss a comparison

There are two possible marks per line of the q=5 Farey cover, with ratio class of order two. Compare two sections by the anchor partition A,B where their marks agree or differ. Within each part, the two sections have the same adjacency status, because changing both marks multiplies determinants by the square of that ratio class. Across the two parts exactly one section has each edge, because changing one mark toggles the ratio class. If both sections covered all edges, each part would therefore lift as a clique. The icosahedral cover has no four-clique: its vertex links are pentagons. Both parts must have three anchors.

But complementary base triples have opposite lift colors. For (∞,0,1) the determinant-product color is positive and for (2,3,4) it is negative. PGL₂(5) acts transitively on triples, and every projective matrix changes both colors by the same factor, so this is a universal complement rule. The two parts cannot both lift as triangles. Conversely split into two triples, lift all three edges of the positive triple and any two edges of the other (two edges are a tree). Toggling over one whole triple then covers all cross comparisons. Thus **two sections cover exactly 14 at best**, and the missing comparison is forced by the same two-color geometry that distinguished quintic packets.

Three sections suffice: start with all marks 1 in affine order 0,1,2,3,4,∞, and use three sections toggling one of 0,1,2 at a time. Any comparison incident to a toggled anchor sees both edge phases, while the untouched triple 3,4,∞ already retains all three edges. This is a nonenumerative proof of sharp bank size three.

## Prime banks past nine

For q odd put N=q+1 and k=(q−1)/2. A marked section has indicator vector f with exactly one one per fiber. The squared neighbor count obeys `||Af||²=3qN`; the sum of those neighbor counts in any fiber is q. If the selected mark in that fiber has d neighbors in the section, minimizing the other k−1 counts at fixed sum q−d gives
`g(d)=d²+(k−1−r)t²+r(t+1)²`, where q−d=(k−1)t+r.
The sum of g(d) over all fibers is at most 3qN. A one-dimensional integer DP bounds the total selected degree sum and hence the number of edges per section. This gives exact **bank size 3 at q=11**, and finite brackets **3–4 at 13, 4–5 at 17, 4–6 at 19** using the explicit banks below. The second-moment cap on a single section is only an upper bound unless separately attained. The search producing upper witnesses is heuristic; the displayed witnesses and integer lower bounds are checked with exact arithmetic.

| q | Upper bound on one section | Minimum bank lower bound | Explicit bank upper bound |
|---|---|---|---|
| 11 | 28 | 3 | 3 |
| 13 | 35 | 3 | 4 |
| 17 | 49 | 4 | 5 |
| 19 | 57 | 4 | 6 |

In the code, rows of a bank specify multipliers at one anchor; columns are whole sections. Affine anchors have representatives (x,1), and infinity is last with (1,0). Every quoted edge test is on the specific pair of marks, not just their favorable bits separately.

```js
const W=[[5,[[1,1,2],[1,2,1],[2,1,1],[1,1,1],[1,1,1],[1,1,1]]],[11,[[3,2,4],[4,3,2],[4,3,5],[3,2,4],[4,3,2],[3,5,4],[5,1,3],[5,1,2],[5,1,2],[1,3,5],[5,4,3],[2,4,3]]],[13,[[1,1,1,1],[2,5,5,1],[6,1,6,1],[2,4,2,5],[6,6,1,3],[5,4,3,4],[4,3,2,2],[4,5,6,2],[4,5,3,4],[3,3,1,2],[1,4,2,5],[4,6,6,2],[3,4,1,4],[3,3,1,1]]],[17,[[8,7,1,2,8],[8,4,8,8,1],[2,6,4,8,5],[5,8,4,5,8],[7,7,3,2,2],[4,7,8,5,8],[5,5,3,1,8],[8,6,2,6,2],[5,3,5,1,1],[1,3,2,4,1],[5,2,3,4,7],[7,3,8,5,6],[6,4,8,1,3],[8,8,8,1,7],[8,2,5,3,1],[3,7,1,2,1],[5,1,1,2,8],[7,3,2,8,1]]],[19,[[3,8,4,4,1,1],[2,7,2,9,7,4],[3,9,4,2,6,4],[1,5,5,8,1,8],[2,5,7,6,1,8],[4,2,1,2,1,8],[7,9,4,7,6,8],[5,5,5,8,8,6],[1,3,6,4,7,3],[5,7,6,5,6,2],[1,5,2,1,3,3],[4,4,1,8,1,7],[9,4,3,5,7,8],[2,7,4,6,5,5],[3,8,3,1,5,8],[6,9,6,8,9,5],[3,4,8,9,5,1],[8,4,7,9,1,8],[5,7,8,7,6,2],[1,8,5,7,4,7]]]];
const E={11:28,13:35,17:49,19:57};
for(const [q,B] of W){
  const mod=x=>(x%q+q)%q,N=q+1,k=(q-1)/2;
  if(B.length!==N || B.some(row=>row.length!==B[0].length || row.some(x=>x<1||x>k))) throw Error("marks");
  for(let i=1;i<N;i++)for(let j=0;j<i;j++)
    if(!B[i].some((a,s)=>[1,q-1].includes(mod(a*B[j][s]*(i===q?1:i-j)))))throw Error("uncovered pair");
  if(q===5)continue;
  let D=[0];
  for(let i=1;i<=N;i++){
    const next=Array(i*q+1).fill(Infinity);
    for(let s=0;s<D.length;s++)for(let d=0;d<=q;d++){
      const t=Math.floor((q-d)/(k-1)),r=(q-d)%(k-1);
      next[s+d]=Math.min(next[s+d],D[s]+d*d+(k-1-r)*t*t+r*(t+1)*(t+1));
    }
    D=next;
  }
  if(D.findLastIndex((v,s)=>!(s%2)&&v<=3*q*N)/2!==E[q])throw Error("degree cap");
}
```

## A deterministic bank on every odd field

For N=2m, identify the line anchors with Z_(2m). For 0≤i<m use the spanning path
`i, i−1, i+1, i−2, i+2, …, i−(m−1), i+(m−1), i−m`.
It uses exactly the m pairs with distinct endpoints summing to 2i−1 and the m−1 such pairs summing to 2i, modulo 2m. Hence the paths partition all comparisons. Each path can be lifted deterministically from an arbitrary first mark by the unique neighbor in the next requested fiber. So a bank of at most (q+1)/2 sections always suffices, including the q≡1 mod 4 case where uniform scalar shifts alone can leave an entire half of the determinant phases unreachable. The general lower bound from the second moment is of order √q. The ratio between these orders is not resolved here.
