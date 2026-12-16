# Compact quartic units via cancellation, and a fifth-moment move on the octic board

The [minimum-flip unit](https://github.com/eliottcassidy2000/math/blob/e2fca3211d07fff82c230e2f66031e4768c182cb/research/gilbreath-odd-quartic-unit-exact-sixteen-flips.md) uses 16 slots over span 158. A small increase in flip count buys a much smaller footprint: **18 flips over span 47**, or **20 flips over span 42**. These are constructive tradeoffs, not optimality assertions at 18 or 20 flips. In contrast, a 16-flip unit needs span **at least 64**, by the exact exhaustive replay below.

## Two nearby payments, with overlap canceled before applying the move

Let the first signed mask add (0,12,14,18,24,28,30,42) and remove (1,11,13,17,25,29,31,41). It has grade-four payment 2431 and zero lower moments. The second mask adds (0,12,21,33) and removes (3,6,27,30), and pays 2430 with zero lower moments. The second mask is the product stencil with lags 3,6,9,15: its payment is their product. The signs at repeated subset sums cancel first. Subtract the second mask after shifting it by −5 or +2. Opposite signs at shared positions cancel; no position has a coefficient of magnitude two. This is one net move, not two successive physical moves with conflicting reads.

Here are the normalized net masks, in both cases with payment +1:

| Span | Adds | Removes |
|---:|---|---|
| 47 | 3,5,17,19,23,27,29,35,47 | 0,12,16,18,21,22,34,36,46 |
| 42 | 0,5,8,12,18,24,28,30,32,42 | 1,2,11,13,17,23,25,31,35,41 |

The respective fifth Newton changes on those origins are 23109 and 6094. All claims can be verified directly by the signed binomial sums. The first mask has legal copies on both independent rounded octic boards.

## Full octic replay with a fifth-moment change of 1,674,877,500

On the [390-toggle octic certificate](https://github.com/eliottcassidy2000/math/blob/7db9c01da6db30121893a46fdbfb32e67e86e1b7/research/gilbreath-octic-1048576-no-reserve-coprime-lag-repair.md#round-first-find-the-switch-in-the-resulting-board) for shape (16,320), take the span-47 mask with dilation 15 at starts 126525 (+) and 93441 (−), after the published repair. Their supports are disjoint, disjoint from all touched slots and holes, and the named occupancies already match. Fourth changes cancel. Fifth changes differ by `(126525−93441)·15⁴ = 1,674,877,500`, since translating any fixed grade-four stencil adds the translation times its grade-four moment to its grade-five moment. The original direct octic verification passes unchanged with **426** total repair toggles and the original 45,070 reversals. This is a way to move the next moment, not a claim of fewer toggles or a nonic solution.

Insert this immediately before the original “Two independent targets” comment, leaving the original lower-moment and original-stencil checks in place:

```js
const U=[[3,5,17,19,23,27,29,35,47],[0,12,16,18,21,22,34,36,46]];
const fifth=()=>S.reduce((s,v,j)=>s+(v?C(j,5):0n),0n);
const before=fifth();
for(const [t,d,s] of [[126525,15,1],[93441,15,-1]])for(let k=0;k<2;k++)for(const x of U[k]){
 const j=t+d*x,add=(k===0)===(s>0);
 if(off.has(j)||touched.has(j)||S[j]!==+!add)throw Error("unit placement");
 touched.add(j);S[j]^=1;
}
if(fifth()-before!==1674877500n||touched.size!==426)throw Error("fifth");
```

For (32,192) the same 18-site stencil also appears with reflection, dilation 3 and negative orientation at start 122784; this is a legal isolated −81 fourth change, not an octic-preserving repair by itself.

## Exact smaller-span exclusion for 16 flips

For 16 flips and odd payment, the residue argument at −1 forces one sign entirely on evens and the other entirely on odds (as in the [sharp parity support theorem](https://github.com/eliottcassidy2000/math/blob/2b52dbb219fcd881e9ac5e4ff7482166557025d0/research/gilbreath-odd-newton-payment-sharp-parity-support.md)). Translate the footprint into [0,63], permit either sign assignment, and enumerate eight-element subsets of each parity. There are 10,518,300 on each side. A match needs identical first three power sums and fourth power sums differing by ±24. The hash below only finds candidate equalities; the exact sums of every hash match are checked. Probe chains are never cut off, so hash collisions cannot delete a match.

```js
function compiled(W){
const E=[],O=[];for(let i=0;i<=W;i++)(i%2?O:E).push(i);
function scan(V,h){
 function rec(j,k,s,t,u,v,m){
  if(k===0){h(s,t,u,v,m);return;}
  for(let i=j;i<=V.length-k;i++){const x=V[i],y=x*x;rec(i+1,k-1,s+x,t+y,u+y*x,v+y*y,m|(1<<i));}
 }
 rec(0,8,0,0,0,0,0);
}
function choose(n,k){let v=1;for(let i=1;i<=k;i++)v=v*(n-i+1)/i;return v;}
const D=new Uint32Array(2**Math.ceil(Math.log2(choose(E.length,8)*1.28))), H=new Uint32Array(D.length), mask=D.length-1, hits=[];
function hash(s,t,u,v){
 let x=Math.imul(s,1013904223)^Math.imul(t,1664525)^Math.imul(u,1597334677)^Math.imul(v,374761393);
 x=Math.imul(x^(x>>>16),0x7feb352d);x=Math.imul(x^(x>>>15),0x846ca68b);return (x^(x>>>16))>>>0;
}
scan(E,(s,t,u,v,m)=>{const h=hash(s,t,u,v);let j=h&mask;while(D[j])j=(j+1)&mask;D[j]=m;H[j]=h;});
function verify(s,t,u,v,em,om){const A=[],B=[];for(let i=0;i<E.length;i++)if(em&(1<<i))A.push(E[i]);for(let i=0;i<O.length;i++)if(om&(1<<i))B.push(O[i]);
 const z=(k)=>A.reduce((q,x)=>q+x**k,0);if(z(1)!==s||z(2)!==t||z(3)!==u||z(4)!==v)return;
 hits.push([Math.max(A.at(-1),B.at(-1))-Math.min(A[0],B[0]),A,B, (v-B.reduce((q,x)=>q+x**4,0))/24]);}
scan(O,(s,t,u,v,m)=>{for(const q of [v-24,v+24]){const h=hash(s,t,u,q);let j=h&mask;while(D[j]){if(H[j]===h)verify(s,t,u,q,D[j],m);j=(j+1)&mask;}}});
return {W,even:choose(E.length,8),odd:choose(O.length,8),hits:hits.sort((a,b)=>a[0]-b[0]).slice(0,12),count:hits.length};}
const res=compiled(63);
if(res.even!==10518300||res.odd!==10518300||res.count!==0)throw Error("span replay");
```

All boards and placements here concern frozen signs, not actual consecutive-prime gaps.
