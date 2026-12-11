# One marked arc detects optimal palette-chart misalignment at orders five and six

Follow-up to [the reversal-palette product formula and order-four rigidity](https://github.com/eliottcassidy2000/math/blob/6a91ea0252cdee83f2890b906e262df7ba38f6b7/05-knowledge/results/gauss_reversal_palette_product_cover_and_rank4_rigidity_20261211.md). A chart independently restricts the states available on each unordered vertex pair. Reversing the reference direction acts by an involution on the palette. Universal means that the chart meets every vertex-permutation orbit.

**Result.** At orders five and six, every minimum-size universal product chart with at least one opposing pair is the lift of a single binary prescription, up to flipping the direction convention separately in each opposing pair. In each order the optimal binary prescription is unique up to vertex permutation. At order six, two test boards suffice to rule out every disagreement between two opposing pairs: both tests use the same binary tournament, with a different edge recolored.

| vertices | binary classes | optimal pins | labeled optimal binary prescriptions | neutral ternary classes | smallest neutral ternary chart |
|---:|---:|---:|---:|---:|---:|
| 5 | 12 | 6 | 120 | 582 | 5,184 |
| 6 | 56 | 8 | 720 | 21,480 | 559,872 |

With \(r\ge1\) opposing pairs, the number of labeled optimal charts is respectively \(120\cdot2^{r-1}\) and \(720\cdot2^{r-1}\). Fixed colors do not affect this count. A chart with only fixed colors is necessarily the full product.

## Why a single marked arc is a useful test

The product theorem implies that each opposing pair uses an optimal binary template on the **same** pinned support \(m\). Fix the first template \(a\), and let \(b\) be that of a second pair. A test board consists of a binary tournament \(x\) whose edge \(e\) is moved to the second opposing pair with its arrow unchanged. Every other edge remains in the first pair. This is a genuine palette board, even when additional colors exist.

Under a vertex permutation, let \(y\) be the new arrow bits and \(h\) the one-bit mask for the new position of \(e\). A permutation embeds the board in the chart exactly when
```
((y ^ a) & m & ~h) == 0   and   ((y ^ b) & m & h) == 0.
```
If the recolored edge lands outside \(m\), no condition involving \(b\) is imposed. This is a test on a pointed class; it avoids enumerating the large mixed-color metagraph. The underlying binary class is retained, but the orbit of the marked edge matters.

## Exact certificates

Edges are numbered from zero in lexicographic order and a direction bit of 1 reverses the listed edge. At order five the representative is \((m,a)=(126,76)\), supported on \(K_{2,3}\). At order six it is \((2012,76)\), supported on \(K_{3,3}\) with one edge removed. The labeled arrows are:

- Order five: `02 30 40 12 13 41`.
- Order six: `30 40 05 31 14 15 23 24`.

For order five the four pointed tournaments \((x,e)=(4,1),(4,5),(8,0),(9,0)\) reject every candidate \(b\) except \(a\) and \(m\mathbin{\mathrm{xor}}a\). For order six the two pointed tournaments \((4,1),(4,6)\) do the same. The latter both reverse edge 2 of the transitive binary board and use a different recolored edge. Running the test separately for each pair of palette orbits proves the asserted alignment. The two surviving choices always work: reorient that palette orbit globally and use the standard binary lift.

To check the binary census, for each size of support start at the board-count ceiling \(\binom n2-\lceil\log_2(\#\text{binary classes})\rceil\). On each support \(m\), intersect the projected bit patterns \(\{y\mathbin{\&}m:y\in O\}\) over the binary orbits \(O\). The survivors are exactly the universal prescriptions. Finally canonize each survivor under permutations. The ternary class counts use Burnside: a coordinate cycle with even reversal parity contributes 3 choices, one with odd parity contributes only the neutral state. No primality assumption on the palette or extrapolation to larger orders is used.

## Standalone exact replay (Node.js)

```js
function maps(n){
 const E=[]; for(let i=0;i<n;i++) for(let j=i+1;j<n;j++) E.push([i,j]);
 function rec(S){return S.length?S.flatMap(x=>rec(S.filter(y=>y!==x)).map(P=>[x,...P])):[[]]}
 return rec(Array.from({length:n},(_,i)=>i)).map(P=>E.map(([i,j])=>{const a=P[i],b=P[j];return 2*E.findIndex(([x,y])=>x===Math.min(a,b)&&y===Math.max(a,b))+Number(a>b)}));
}

function run(n){
const T=maps(n),M=n*(n-1)/2,V=(1<<M)-1;
const N=new Uint8Array(V+1),O=[];
for(let x=0;x<=V;x++)if(!N[x]){
  const Y=[];for(const t of T){let y=0;for(let i=0;i<M;i++)y|=((x>>(t[i]>>1)&1)^(t[i]&1))<<i;if(!N[y]){N[y]=O.length+1;Y.push(y);}}O.push(Y);
}
O.sort((x,y)=>x.length-y.length);
const pop=x=>{let c=0;for(;x;x&=x-1)c++;return c;};
let D=[],u=0;
for(let l=M-Math.ceil(Math.log2(O.length));l>=0;l--){
 for(let m=0;m<=V;m++)if(pop(m)===l){
 let A=[...new Set(O[0].map(y=>y&m))];
 for(let i=1;i<O.length&&A.length;i++){
 const J=new Set(O[i].map(y=>y&m));A=A.filter(a=>J.has(a));
 }
 for(const a of A)D.push([m,a]);
 }
 if(D.length){u=l;break}
}
function canon(m,a){let d=Infinity;for(const t of T){let mm=0,aa=0;for(let i=0;i<M;i++)if(m>>(t[i]>>1)&1){mm|=1<<i;aa|=((a>>(t[i]>>1)&1)^(t[i]&1))<<i;}d=Math.min(d,mm*(V+1)+aa);}return d}
const R=new Map();for(const [m,a] of D){const k=canon(m,a);if(!R.has(k))R.set(k,[m,a,0]);R.get(k)[2]++;}
return {n,u,types:O.length,orbits:[...R],count:D.length,D}
}

function burn(n,p,f){
 const T=maps(n),M=n*(n-1)/2;let count=0;
 for(const t of T){let v=0,c=1;for(let i=0;i<M;i++)if(!(v>>i&1)){let j=i,s=0;do{v|=1<<j;s^=t[j]&1;j=t[j]>>1;}while(i!==j);c*=s?f:p;}count+=c;}
 return count/T.length;
}
const assert = require("node:assert/strict");
// A witness (x,e) is the binary board x with edge e moved to the
// second opposing pair, preserving its binary direction.
function missed(n,m,a,b,x,e){
 return !maps(n).some(t=>{
  let y=0, h=0;
  for(let i=0;i<t.length;i++){
   const j=t[i]>>1;
   y|=((x>>j&1)^(t[i]&1))<<i;
   if(j===e)h=1<<i;
  }
  return ((y^a)&m&~h)===0 && ((y^b)&m&h)===0;
 });
}
for(const [n,N,u,K,m,a,palette,witnesses] of [
 [5,12,6,120,126,76,582,[[4,1],[4,5],[8,0],[9,0]]],
 [6,56,8,720,2012,76,21480,[[4,1],[4,6]]]
]){
 const d=run(n);
 assert.deepEqual([d.types,d.u,d.count,d.orbits.length],[N,u,K,1]);
 assert(d.D.some(([mm,b])=>mm===m&&b===a));
 assert.equal(burn(n,3,1),palette);
 for(const [mm,b] of d.D)if(mm===m)
  assert.equal(witnesses.some(([x,e])=>missed(n,m,a,b,x,e)),
   b!==a&&b!==(m^a));
}
```
