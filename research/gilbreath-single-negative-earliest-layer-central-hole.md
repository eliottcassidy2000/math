# Earliest full-rank negative gate and two central holes

The [fixed midpoint-boundary construction](https://github.com/eliottcassidy2000/math/blob/201bbf9399a6b2aa83fbe3295e63e7755549bb7a/research/gilbreath-one-midpoint-sign-full-interior.md) gives full rank at (P/2,0). Its layer is **the earliest possible** for any single negative gate at all dyadic widths P≥8. Moving the sign along that earliest layer is not free: its two central positions always fail. The audit below finds that all other positions on the earliest layer succeed through width 128; that sufficiency for arbitrary width is not asserted.

## Setup

Use P=2H, and P a power of two. The gate (u,i) is mod-four invisible iff i & u≠0 by Lucas. Its response mask is supported at i+k for k a bit submask of u, with activation initially binom(P−1−u,i)/2 mod 2. A sole negative at (v,j) changes this activation iff u<v, i≥j, i−j⊆v−u, and j&v=0, by the [two-binomial sign test](https://github.com/eliottcassidy2000/math/blob/e251e8d547bd67fb7680d6752b75ed6d7c4bef98/research/gilbreath-simultaneous-invisible-toggles-mod-eight.md). All changed masks are contained in [j,j+v], since i+u≤j+v. With the all-positive signs, every active mask is even on every Hamming-weight slice ([positive slice law](https://github.com/eliottcassidy2000/math/blob/e805a640ec57152058600bbad57676306cc64388/research/gilbreath-mod-eight-inactive-gates-hamming-slices.md)).

## Why earlier layers cannot work

If v<H and j&v=0 then [j,j+v] lies in a single half, since j+v is the bitwise union. In the lower half the only point of weight log₂(P)−1 is H−1. No changed mask can reach it: that would force i+u=H−1, implying i&u=0 since this sum has all lower bits one. Thus parity on that whole Hamming slice remains even. In the upper half the only point of weight one is H. Reaching it would force i=H and u<H, again i&u=0. So the weight-one slice remains even instead. This is a genuine restriction beyond even global parity, in either case. If j&v≠0, no activation changes at all. The existing boundary construction shows that the next layer v=H suffices.

## The two central positions have a named invariant

Set A=H/2 and place the negative at (H,A). The truncated power-of-two set **{1,2,4,…,A}** has even parity on every response. Changing an activation cannot affect positions below A. A changed mask touching A has i=A, u<H and A&u≠0. Subtracting i=A from P−1−u has exactly one borrow: the bit A is zero and the bit H is one. Hence those masks were originally active and are switched off, not on.

It remains to show that any originally active mask odd on {1,2,4,…,A} is switched off. It must contain H, since the full weight-one slice has even parity. It must also have i≤A. If i<A, containment forces H−i⊆u. At the lowest set bit of i, H−i has a one, so the subtraction of i from P−1−u must borrow there. At the next bit, either i has a one, or H−i has a one and forces u's bit to be one. Either way the borrow persists, contradicting exactly one borrow for an active invisible gate. Thus i=A. Containment of H forces A⊆u, and u≤P−1−i; if u≥H, containment of A together with H implies an active mask could occur only with u in [H+A,P−1−A], which is empty since P=4A. Consequently u<H, and these gates are precisely among those switched off. This proves the invariant. Reflection i↦P−1−u−i in each layer sends A to A−1 at v=H and gives the reflected invariant.

| P | Full-rank signs over all layers | Full-rank signs at earliest layer |
|---:|---:|---:|
|8|2|2|
|16|14|6|
|32|58|14|
|64|202|30|
|128|654|62|

The calculation is for fixed signed transport, not a claim that an actual prime-gap triangle realizes the signs. In particular a single marker's position, not only its weight, can determine access to an entire class of readouts.

## Exact replay (Node.js)
```js
function audit(P){
const gs=[];for(let u=1;u<P;u++){let B=1n;const n=P-1-u;
 for(let i=0;i<=n;i++){if((B&1n)===0n){let m=0n;for(let k=u;;k=(k-1)&u){m|=1n<<BigInt(i+k);if(!k)break;}gs.push([u,i,B%4n===2n,m]);}B=B*BigInt(n-i)/BigInt(i+1);}
}
function rank(v,j){const tab=Array(P).fill(0n);let r=0;for(const [u,i,a,m] of gs){const x=i-j,b=u<v&&x>=0&&(x&(v-u))===x;if(a===b)continue;
 let y=m;while(y){const p=y.toString(2).length-1;if(!tab[p]){tab[p]=y;r++;break}y^=tab[p];}}
 return r;
}
const F=[];for(let v=0;v<P;v++){const a=[];for(let j=0;j<P-v;j++)if((j&v)===0&&rank(v,j)===P-3)a.push(j);if(a.length)F.push([v,a]);}return F;
}
for(const [P,N] of [[8,2],[16,14],[32,58],[64,202],[128,654]]){
 const f=audit(P),H=P/2;
 if(f[0][0]!==H||f[0][1].length!==H-2||f[0][1].includes(H/2)||f[0][1].includes(H/2-1)||
 f.reduce((s,[v,J])=>s+J.length,0)!==N)throw Error("rank audit mismatch");
}
console.log("verified");
```
