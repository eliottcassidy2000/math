# A single word-dependent swap can miss the fair Hamming-shell envelope

The [exchangeable-shell atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/db37aab2c0fbbe9c150c9459822495b9d5886664/abstract-concepts/exchangeable-apex-rejection-hamming-shells.md) gives a model-independent shell bound, and [Hadamard's subset-XOR theorem](https://github.com/eliottcassidy2000/math/commit/7ac376e08e3142e6c5c00a704add2242834fc1da) attains it with one adaptive choice of transposition when a=1. For length two the answer changes, even with full access to the word. This concerns exchangeable marks and return-the-apex rejection rules; it does not impose a deadline or assert that prime marks are independent.

## Ten slots are the first obstruction

Take n=10 and a=2. The Lucas starts are 0 and 8, so the apex is z₀z₁ XOR z₈z₉. At Hamming weight 6 there are exactly 110 output-1 words: choose the full pair in two ways and choose four more marks, excluding completions that fill the other pair. The count is 2(C(8,4)−C(6,2))=110. The 100 output-0 words are the minority.

The minority word 0011111100 is isolated in the opposite-output one-swap graph. Both marked pairs are empty, and a swap can put at most one 1 into either. Hence no fair involution using one swap per accepted word can attain the 200-word shell envelope. In fact the maximum number of matched pairs is 99. An exact matching replay finds this as the **only** deficient shell through n=10, among 438 (n,a,weight) triples. Permitting up to two transpositions repairs all 438 shells. Consequently for this ten-slot band the best one-swap fair acceptance probability is exactly the unrestricted envelope minus 2θ⁶(1−θ)⁴ for Bernoulli(θ), and two transpositions suffice to attain the envelope. The exact 99, minimal n, and two-transposition sufficiency are finite results. The isolated-vertex upper bound is analytic.

Another analytic obstruction uses n=18, a=2, so the pairs are at the two ends again. At weight 14, output 1 has 2(C(16,12)−C(14,10))=1638 words, and output 0 has 1422. The word with just the middle 14 ones is an isolated minority vertex again. Neither example is the tiled-block situation in which every position belongs to a tile.

## The acceptance polynomial for any fixed swap is another uniform band

Write H for the length-a interval XOR and swap slots i,j. Then H(z) XOR H(swap z)=(z_i XOR z_j)K, where K is the XOR of monomials from intervals containing exactly one of the slots, with that slot removed. Delete *both* swapped positions and compress the ordered remaining slots. Each qualifying interval becomes contiguous and has length exactly a−1: the second removed slot was outside it. Coincident surviving intervals cancel in pairs. Thus the [linear uniform-band cut transfer](https://github.com/eliottcassidy2000/math/commit/b78279303fd63606c42b7957e9115c407cd5706b) computes a fixed swap's exact weighted acceptance in O(n) arithmetic operations at a specified bias. At a=1, K is the constant parity of the qualifying singleton terms. Over a formal weight variable, if A_K(t)=Σ_(K(w)=1) t^|w|, the fixed swap's layer enumerator is 2t A_K(t); the factor 2 accounts for the two orders of distinct swapped bits. This computes all layer counts for a fixed swap, not Hall matching for a word-dependent choice.

## Exact shell replay

The bipartite matching uses augmenting paths; for radius two, the cross-output graph includes both one replacement and two disjoint replacements. These are exactly the permitted distances achievable by at most two coordinate transpositions at fixed weight.

```js
function run(N,R=1){
 const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
 let cases=0,first=null, gaps=[];
 for(let n=2;n<=N;n++)for(let a=1;a<=n;a++){
  const m=n-a, intervals=[];
  for(let j=0;j<=m;j++)if((j&m)===j)intervals.push(((1<<a)-1)<<j);
  const val=x=>intervals.reduce((s,I)=>s^+((x&I)===I),0);
  const W=Array.from({length:n+1},()=>[[],[]]);
  for(let x=0;x<1<<n;x++)W[pc(x)][val(x)].push(x);
  const adj=x=>{const A=[];for(let i=0;i<n;i++)if(x>>i&1)for(let j=0;j<n;j++)if(!(x>>j&1)){
    const y=x^(1<<i)^(1<<j);if(val(x)!==val(y))A.push(y);}
  if(R===2)for(let i=0;i<n;i++)if(x>>i&1)for(let j=i+1;j<n;j++)if(x>>j&1)for(let k=0;k<n;k++)if(!(x>>k&1))for(let l=k+1;l<n;l++)if(!(x>>l&1)){const y=x^(1<<i)^(1<<j)^(1<<k)^(1<<l);if(val(x)!==val(y))A.push(y);}return A;};
  for(let k=0;k<=n;k++){
   const [X,Y]=W[k].slice().sort((x,y)=>x.length-y.length), M=new Map();
   function step(x,seen){for(const y of adj(x))if(!seen.has(y)){seen.add(y);if(!M.has(y)||step(M.get(y),seen)){M.set(y,x);return true;}}return false;}
   for(const x of X)step(x,new Set());
   if(M.size<X.length){
    if(!first){const U=new Set(X.filter(x=>![...M.values()].includes(x))),V=new Set();for(const x of U)for(const y of adj(x))if(!V.has(y)){V.add(y);if(M.has(y))U.add(M.get(y));}
     first={n,a,k,dim:X.length,other:Y.length,size:M.size,U:[...U],V:[...V],intervals};
    }
    gaps.push([n,a,k,X.length,Y.length,M.size]);
   }
   cases++;
  }
 }
 return {cases,first,gaps};
}
const r=run(10,1),r2=run(10,2);
if(r.cases!==438||r.gaps.map(x=>x.join()).join(";")!=="10,2,6,100,110,99"||
  r.first.U.join()!=="252"||r.first.V.length||r2.cases!==438||r2.gaps.length)
 throw Error("shell census");
```
