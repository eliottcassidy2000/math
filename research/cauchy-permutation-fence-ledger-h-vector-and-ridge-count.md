# The full swap-ledger h-vector from marked merge descents

Use the [simple normal-cone tree](https://github.com/eliottcassidy2000/abstract-structures/blob/67f988022caf7a7bad00bf8e91a9e9ad9f7aa6e2/abstract-concepts/permutation-fence-ledger-simple-polytope.md) and the [partition/zero face criterion](https://github.com/eliottcassidy2000/math/blob/0c345fa53565f047a9088401b5c879a6be1e931a/research/nemenyi-permutation-fence-face-lattice-and-delzant-basis.md). The entire h-vector can be evaluated using only a partition and the last selected pair as state. Also the number of ridges admits a closed Bell/Stirling count.

## Merge-descent recurrence

Fix distinct objective weights with an arbitrary ordering on the possible swaps. At an ordered Cayley tree, one improving move comes from each adjacent priority inversion, and one comes from each unused pair whose objective weight is greater than that of its owner merge. These are exactly the comparisons in the normal-cone tree; crossing its corresponding wall follows the improving direction when the original objective violates that comparison.

When choosing the next tree edge e between two current blocks, charge one if its weight exceeds the preceding edge's weight. Also charge once for each higher-weight pair connecting the same two blocks, since exactly those pairs receive e as their owner now. They cannot be tree edges later, and could not have been selected earlier while the two blocks were still distinct. No earlier merge data other than the current blocks and the preceding edge enter either charge. Sum the monomial for that charge times the continuation polynomial over all joining edges; the one-block state contributes 1.

The coefficient of t^j counts vertices with j improving edges. For a simple polytope it is the h-vector (one may equivalently use decreasing edges). Indeed each face has one objective minimum, and a face of dimension k at that minimum is determined by a k-subset of its improving edges. Thus f_k=∑_j binom(j,k) h_j; this also explains why the polynomial is independent of the chosen distinct edge priorities.

| Labels n | h-vector (first half, reflect to complete) | Memo states |
|---:|---|---:|
| 4 | 1, 14, 33 | 25 |
| 5 | 1, 51, 256, 511, 681 | 141 |
| 6 | 1, 202, 2043, 6874, 13305, 19290, 23515, 25060 (one central coefficient) | 766 |
| 7 | 1, 876, 17333, 94662, 265483, 510651, 782202, 1037436, 1247723, 1381423, 1425460 (one central coefficient) | 4243 |

For example the full f-vector at four names, including the whole polytope, is (96,240,226,99,19,1). Its gamma expansion in t^i(1+t)^(d−2i) starts (1,9,−4), so the simple ledger polytope need not have nonnegative gamma coefficients. The replay also gives n=8 and 9; at n=9 it uses 149,005 memo states rather than iterating through more than 192 billion ordered trees.

## Exact ridge count

Set m=binom(n,2), d=m−1, with B_n the Bell numbers and S(n,k) ordinary Stirling numbers of the second kind. For n≥4,
```
f_(d−2) =
 binom(m,2)
 + m(B_n−2−B_(n−2))
 + ∑_(k=2)^(n−1) S(n,k)(B_k−2).
```
The three terms count pairs of zero-coordinate facets, mixed facet pairs, and pairs of partition facets. Every two zeros are allowed since deleting any two edges leaves K_n connected. A zero pair xy is incompatible with a partition facet exactly if {x,y} is a block: in any larger block deleting a single edge does not disconnect, and the contracted coarsening still connects unless the quotient is just two singleton blocks (impossible here). There are B_(n−2) such incompatible partitions per pair. Finally two partition facets meet exactly if strictly comparable; a partition with k blocks has B_k−2 strictly coarser partitions other than the indiscrete partition. Because the polytope is simple, each compatible pair defines one ridge, and every ridge comes from exactly two facets.

Consequently h_2=f_(d−2)−(d−1)(m+B_n−2)+binom(d,2), matching every row above (and h_1=B_n−1). This is an abstract repair-ledger face enumeration, not a statement about actual prime runs.

```js
function ledgerMemoH(n){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const d=E.length-1,M=new Map();
 function suffix(part,prev,cc){
  if(cc===1)return [1n];
  const key=part.join(",")+":"+prev;
  if(M.has(key))return M.get(key);
  let h=[];
  for(let e=0;e<E.length;e++){
   const [i,j]=E[e],a=part[i],b=part[j];if(a===b)continue;
   let t=+(prev>=0&&e>prev);
   for(let f=e+1;f<E.length;f++){const [u,v]=E[f];if((part[u]===a&&part[v]===b)||(part[u]===b&&part[v]===a))t++;}
   const q=suffix(part.map(x=>x===Math.max(a,b)?Math.min(a,b):x),e,cc-1);
   for(let j=0;j<q.length;j++)if(q[j])h[j+t]=(h[j+t]||0n)+q[j];
  }
  h=Array.from(h,x=>x||0n);M.set(key,h);return h;
 }
 const h=suffix(Array.from({length:n},(_,i)=>i),-1,n);
 if(h.length!==d+1||h.some((x,i)=>x!==h[d-i])||h.reduce((s,x)=>s+x,0n)!==BigInt(n)**BigInt(n-2)*Array.from({length:n-1},(_,i)=>BigInt(i+1)).reduce((s,x)=>s*x,1n))throw Error("checks");
 return {h:h.map(String),states:M.size};
}
for(let n=4;n<=9;n++)console.log(n,ledgerMemoH(n));
```

See [the exact ordered-tree vertex count](https://github.com/eliottcassidy2000/abstract-structures/blob/8aca8a70affbc44fff1430e665f378c3ad02c4c6/abstract-concepts/permutation-fence-ledger-vertices-ordered-cayley.md) and the [partition-facet incidences](https://github.com/eliottcassidy2000/math/blob/e8e687ee9e0ef91b711d1a285477c63c49e24cbe/research/lagrange-permutation-swap-polytope-facets-and-incidence.md).
