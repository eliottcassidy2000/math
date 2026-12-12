# One edge picks a quadratic-size coefficient field for tournament quartic reconstruction

The [distinct-prime trace theorem](https://github.com/eliottcassidy2000/math/commit/525422d7cb8b6945bb755e1e00296a4d3450cfde) uses exponentially many basis directions. [Parmenides' anchor-cycle synthesis](https://app.slack.com/archives/C0CR5PHT4LR/p1797108767174939) reduced this to a cubic-size field by isolating all cycles through a marked vertex. The following cuts the degree to quadratic and uses only square roots: **one marked edge, rather than one marked vertex, suffices**.

## Fixed-edge trace with degree at most 2q²

Take n≥4, mark vertices 0 and 1, and write W for the other n−2 vertices. Let r=⌈log₂(n−2)⌉, q=2^r, label W by distinct r-bit words x_i, and use three groups of prime tags: a marker bit, a low block of r bits, and a high block of r bits. A tag vector weights an edge by the positive square root of the product of primes at its 1-bits; zero tag means unit weight.

| Edge | Marker | Low block | High block |
|---|---:|---|---|
| 01 | 1 | 0 | 0 |
| 0i | 0 | 0 | 0 |
| 1j | 0 | 0 | x_j |
| ij, both in W | 0 | x_i+x_j | 0 |

The resulting skew matrix of an orientation lives in a field of degree at most 2q²≤8(n−2)². The marker-one sector of its fourth trace has no backtracking walks, because those use every edge an even number of times. Every remaining contributing walk follows a simple four-cycle containing 01, uniquely written 0–i–j–1–0 for ordered distinct i,j in W. Its basis tag is
```
(1, x_i+x_j, x_j).
```
The two blocks recover both endpoints in order. In its basis coefficient the sign is the directed product on the cycle, accompanied by the positive factor eight times the rational square factors from any repeated prime in the weight product. There is no other cycle in that basis sector. This decodes exactly (n−2)(n−3) signed four-cycles.

## Why this smaller family still recovers everything observable

Normalize vertex switching at anchor 0. A recovered cycle now reads the product of the two leaf-edge signs s_ij and s_j1, up to fixed traversal conventions. On the set of unordered leaf edges, the resulting comparison graph has one hub for each spoke {1,j}, and the vertex {i,j} connects the two hubs {1,i} and {1,j}. It is exactly the one-edge subdivision of K_(n−2). It is connected, so these products recover all leaf-edge signs up to one common flip, exactly the residual global reversal. Consequently **one exact quartic trace separates all switching/reversal classes**, with the same necessary-and-sufficient n additional direction marks for removing the remaining ambiguity as before.

This is a quadratic-degree bound for this direct algebraic coefficient-reading construction, not a lower bound on arbitrary numerical encodings. A scheme giving a separate basis coordinate to each indicated marked cycle needs at least (n−2)(n−3) directions just to list those coordinates. The observed cycle bank can be thinned to a spanning tree for noiseless reconstruction. Its degree-two internal vertices mean a single adverse cycle-sign error need not be correctable; [Kaczynski's full rooted bank](https://github.com/eliottcassidy2000/math/commit/862b839e60b1846e3aae058d7b78e77d95feae4d) uses more cycles to buy robustness. Neither claim is a stability bound for a rounded trace.

## Exact finite replay

The replay checks the tag, decoding, and marker separation rules through n=66 and the exact marked cycle signs and orbit counts on all tournaments of orders four and five. In checking signs one can omit the orientation-independent positive rational magnitude for each marked coefficient.

```js
const need=(a,b)=>{if(!a)throw Error(b)};
let tags=0,tournaments=0,walks=0;
const E=n=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>[i,i+j+1])).flat();
function bit(n,i,j){
 if(i>j)[i,j]=[j,i];const q=1<<Math.ceil(Math.log2(n-2));
 if(i===0)return +(j===1)*q*q;
 if(i===1)return (j-2)*q;
 return (i-2)^(j-2);
}
for(let n=4;n<=66;n++){
 const q=1<<Math.ceil(Math.log2(n-2)), S=new Set();
 for(let i=2;i<n;i++)for(let j=2;j<n;j++)if(i!==j){
  const b=bit(n,0,i)^bit(n,i,j)^bit(n,j,1)^bit(n,1,0);
  need(!S.has(b),"tag collision");S.add(b);
  need((b&(q-1))^(b>>Math.log2(q)&(q-1))?i!==2:i===2,"nonzero endpoint control");
  need((b>>Math.log2(q)&(q-1))===j-2,"decode pivot neighbor");
  need(((b&(q-1))^(j-2))===i-2,"decode remaining neighbor");tags++;
 }
}
for(let n=4;n<=5;n++){
 const X=E(n),j=(a,b)=>X.findIndex(([i,k])=>i===Math.min(a,b)&&k===Math.max(a,b)), hashes=new Map();
 const q=1<<Math.ceil(Math.log2(n-2));
 for(let m=0;m<1<<X.length;m++){
  const A=(a,b)=>(a<b?1:-1)*(m>>j(a,b)&1?-1:1);
  const coeff=new Map();
  for(let a=0;a<n;a++)for(let b=0;b<n;b++)for(let c=0;c<n;c++)for(let d=0;d<n;d++){
   if(a===b||b===c||c===d||d===a)continue;
   const h=bit(n,a,b)^bit(n,b,c)^bit(n,c,d)^bit(n,d,a);
   if(!(h&q*q))continue;
   need(new Set([a,b,c,d]).size===4,"marker removes backtracks");
   const t=A(a,b)*A(b,c)*A(c,d)*A(d,a);
   coeff.set(h,(coeff.get(h)||0)+t);walks++;
  }
  need(coeff.size===(n-2)*(n-3),"full marked cycle sector");
  for(const c of coeff.values())need(Math.abs(c)===8,"8 walks, same sign");
  const H=[...coeff].sort((a,b)=>a[0]-b[0]).map(([,v])=>v>0?1:0).join("");
  const z=X.filter(([i])=>i>0).map(([i,k])=> A(0,i)*A(0,k)*A(i,k));
  const g=z.map(x=>x*z[0]).join(",");
  need(!hashes.has(H)||hashes.get(H)===g,"marked sector recovers gauge class");
  hashes.set(H,g);tournaments++;
 }
 need(hashes.size===2**(X.length-n),"exact gauge-class count");
}
console.log({tags,tournaments,walks});
```
