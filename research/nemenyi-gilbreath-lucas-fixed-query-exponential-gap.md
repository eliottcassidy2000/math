# A fixed Lucas membership bank needs 120 queries where feedback needs seven

For a width-s charge table, a query specifies **one nonzero syndrome** and asks whether its minimum charge is one. The [optimal adaptive construction](./lagrange-gilbreath-lucas-fiber-optimal-single-membership-reads.md) needs seven queries at s=64. A clean fixed nonadaptive bank needs exactly **120**. In general if N(s) is the number of distinct tables, the fixed cost is exactly N(s)−1. At widths 4, 8, 16, 32, 64 the respective fixed costs are 4, 11, 26, 57, 120.

## Every literal query is a low-bit cylinder

Write S_j for the support of Pascal row j, padded by zeros on both sides. A nonzero syndrome has charge one iff it occurs as a window of this row. Reflection makes forward and backward windows equivalent. We prove by induction on window length that the set of accepting j is either empty or one congruence class modulo a power of two. The class may be all j.

Lucas recurrence doubles the support of row h to make row 2h; therefore in an even row all ones live in one parity of the window. Row 2h+1 instead duplicates each bit in adjacent pairs, with a possible partial pair at each edge of the window.

- A singleton at an endpoint is universal: place it at the first or last support point and take the remaining positions outside the support.
- If all the ones are at the same window parity but the query is not that endpoint singleton, the row must be even. Indeed in an odd row if adjacent ones are absent, the only possible ones are partial pairs at the two ends. Two such partial pairs have opposite parity, and a lone partial pair is an endpoint singleton. So select just the parity occupied by the ones and apply induction to that compressed window in row h.
- If both parities occur, the row must be odd. If the query is all ones, its membership means precisely that row h contains a run of ceil(s/2) ones, by choosing the most favorable alignment. Otherwise every interior transition between 0 and 1 must occur between pairs. If those transitions do not agree on one parity, reject. If they do, they determine the unique pairing alignment. Collapse the complete pairs and the at-most-two partial pairs to a shorter window for row h.

This determines the next low bit of j and recurses on a shorter nonzero word. The width-one and width-two cases are covered by the endpoint singleton and all-ones rules. In the nonconstant both-parity case s≥3, the collapsed width is strictly smaller.

## Why adaptivity makes such a large difference

Congruence classes modulo powers of two are nested or disjoint. Their images on the finite set of charge-table fibers are also nested or disjoint, since every literal query is constant on a fiber. A bank of k such sets partitions the table universe into at most k+1 nonempty atoms: a new set can split at most one atom (the one in its smallest selected strict superset, or in the ambient universe). Hence at least N(s)−1 fixed queries are required.

Conversely all literal queries together separate the fibers, by the [adaptive construction](./lagrange-gilbreath-lucas-fiber-optimal-single-membership-reads.md). Starting with no tests, pick any query splitting an unresolved atom and repeat until the partition is discrete. Each split adds exactly one atom, so this constructs a fixed bank of N(s)−1 queries. This is a local lookup result, not a bound on reading actual prime half-gaps.

The proof is a charge-table counterpart of the [Zeckendorf/Ferrers carry lookup](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md): low-bit branching saves adaptive depth, while a fixed family of nested tests creates only one extra region per read.

## Replay

```js
function cylinder(w){
 const n=w.length,q=w.reduce((a,b)=>a+b,0);
 if(q===0)return null;
 if(q===1&&(w[0]||w[n-1]))return [0,0];
 if(q===n){
   const [a,k]=cylinder(Array(Math.ceil(n/2)).fill(1));
   return [2*a+1,k+1];
 }
 const where=w.flatMap((b,i)=>b?[i]:[]);
 if(where.every(i=>i%2===where[0]%2)){
   const C=cylinder(w.filter((_,i)=>i%2===where[0]%2));
   return C?[2*C[0],C[1]+1]:null;
 }
 const edges=w.flatMap((x,i)=>i+1<n&&x!==w[i+1]?[i%2]:[]);
 if(edges.some(b=>b!==edges[0]))return null;
 const half=1-edges[0], small=[];
 for(let i=0;i<n;){
   if(i===0&&half){small.push(w[i++]);continue;}
   small.push(w[i]);i+=2;
 }
 const C=cylinder(small);
 return C?[2*C[0]+1,C[1]+1]:null;
}
function raw(s,j){let L=new Set;for(let k=0;k<j+s;k++){let w=0;for(let i=0;i<s;i++)if(0<=k-i&&k-i<=j&&((k-i)&j)===(k-i))w|=1<<i;if(w)L.add(w);}return L;}
let checks=0;
for(let s=1;s<=12;s++){
 const R=1<<Math.ceil(Math.log2(s)),actual=new Map;
 for(let j=0;j<2*R;j++)for(const w of raw(s,j))actual.set(w,(actual.get(w)||0n)|(1n<<BigInt(j)));
 for(let w=1;w<1<<s;w++){
   const c=cylinder(Array.from({length:s},(_,i)=>w>>i&1));let pred=0n;
   if(c)for(let j=0;j<2*R;j++)if(j%(2**c[1])===c[0])pred|=1n<<BigInt(j);
   if(pred!==(actual.get(w)||0n))throw Error(JSON.stringify({s,w,c,p:String(pred),r:String(actual.get(w))}));
   checks++;
 }
}
console.log({checks});
```
