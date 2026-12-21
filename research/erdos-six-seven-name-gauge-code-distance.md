# Adding a seven-name orbit preserves the six-name code distance

Use the [seven-name disjoint-trade gauge Q](https://github.com/eliottcassidy2000/math/blob/05f379c39d52f3c03b850ef7134b8d886143ef7b/research/erdos-seven-name-cubic-gauge-disjoint-trade.md), [all six-name gauges](https://github.com/eliottcassidy2000/math/blob/9d963db6dae7bbc489de81b45f8f86857d25e5a8/research/lagrange-ten-slab-six-name-cubic-gauge-classification.md), and [Neményi's six-name distance census](https://github.com/eliottcassidy2000/math/blob/c1be9b556533cc5446ff147e93e4d3483373d412/research/nemenyi-ten-slab-six-name-gauge-code-distance.md). Distances are measured on the 126 opposition representatives and modulo overall sign (take the smaller distance to the two orientations).

* Q has distance **16** from the six-name family. Exactly two gauges attain it, both on support {0,2,3,4,5,6}.
* Inside the coordinate orbit of Q the minimum nonzero distance is also **16**; Q has four neighbors at that distance. The replay enumerates each orbit word twice, due to its one nonidentity support reflection (or checks that count through the zero-distance multiplicity).
* Thus adding **this whole seven-name orbit** does not lower the full combined minimum, which is still 12 on the opposition representatives (24 on all 252 named sites), attained in the six-name family. Eleven wrong named sites can still be corrected. This does not claim a distance for all seven-name or all cubic gauges.

Proof by exact finite comparison. By permutation invariance it suffices to fix Q. For each possible support I, aggregate the Q signs by their intersection pattern on I. The inner product against any supported gauge is a dot product against those 64 or 128 aggregate sums; then projective distance is (126−|inner product|)/2. The following Node.js replay checks every support and every gauge on it.

```js
const pop=x=>{let n=0;while(x){x&=x-1;n++}return n};
const seq=n=>Array.from({length:n},(_,i)=>i);
const perms=A=>A.length?A.flatMap(i=>perms(A.filter(j=>j!==i)).map(q=>[i,...q])):[[]];
const mask=(a,b)=>(1<<a)|(1<<b);
const sw=(x,a,b)=>(((x>>a)^(x>>b))&1)?x^mask(a,b):x;
const G0=new Set([3,6,12,24,33,48]);
const H0=new Set([6,12,24,34,48]), J0=new Set([6,20,24,34,40]);
function read(x,G,H){
 x&=63;const k=pop(x);
 if(k>3)return -read(x^63,G,H);
 if(k===0)return -5;
 if(k===1)return -1;
 if(k===2)return G.has(x)?-1:1;
 return x&1?(H.has(x^1)?1:-1):(H.has((x^63)^1)?-1:1);
}
const Q=x=>read(sw(x,1,6),G0,H0)+read(x,G0,J0)-read(x,G0,H0);
const X=seq(1024).filter(x=>(x&1)&&pop(x)===5), ref=X.map(Q);
const factors=new Map(), pentagons=new Map();
for(const v of perms([1,2,3,4,5])){
 const f=[0,...v].map((i,j,a)=>mask(i,a[(j+1)%6])).sort((a,b)=>a-b);
 const h=v.map((i,j)=>mask(i,v[(j+1)%5])).sort((a,b)=>a-b);
 factors.set(f.join(),new Set(f));pentagons.set(h.join(),new Set(h));
}
for(const x of seq(64).filter(x=>pop(x)===3&&(x&1))){
 const f=seq(64).filter(y=>pop(y)===2&&((y&x)===y||(y&(63^x))===y));
 factors.set(f.join(),new Set(f));
}
const S=[];
for(const g of factors.values())for(const h of pentagons.values())S.push(seq(64).map(x=>read(x,g,h)));
const W=perms(seq(7)).map(pi=>seq(128).map(x=>{
 const k=pop(x);
 return k>=2&&k<=5?Q(pi.reduce((v,i,j)=>v|((x>>j&1)<<i),0)):0;
}));
function count(k,words){
 const hist=Array(64).fill(0), bestSupports=new Set();
 for(const m of seq(1024).filter(x=>pop(x)===k)){
  const ids=seq(10).filter(i=>m>>i&1), A=Array(1<<k).fill(0);
  X.forEach((x,j)=>A[ids.reduce((v,i,l)=>v|((x>>i&1)<<l),0)]+=ref[j]);
  for(const v of words){
   let dot=0;for(let i=0;i<A.length;i++)dot+=A[i]*v[i];
   const d=(126-Math.abs(dot))/2;
   hist[d]++;if(d===16)bestSupports.add(m);
  }
 }
 return {hist,bestSupports};
}
if(S.length!==840||W.length!==5040)throw Error("family size");
const s=count(6,S),w=count(7,W);
if(s.hist.slice(0,16).some(Boolean)||s.hist[16]!==2||
   s.bestSupports.size!==1||!s.bestSupports.has(125))throw Error("six-to-seven");
if(w.hist[0]!==2||w.hist.slice(1,16).some(Boolean)||w.hist[16]!==8)
 throw Error("seven orbit");
```
