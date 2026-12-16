# Primitive local flips give an explicit width for a four-hole octic

The [eventual integral-jet theorem](https://github.com/eliottcassidy2000/math/blob/c52594191f7edd98277bbe8a85b553780a032639/research/gilbreath-four-hole-octic-eventual-integral-jet-construction.md) repairs the five Newton coefficients at some width by repeatedly applying two coprime gadgets. Here are **unit gadgets at every grade 0–4**, with the grade-four unit occupying only three neighboring 32-slot neutral blocks. Dyadic dilation gives an exact radix repair. In particular the named shape (32,192), at a=0 with lone signs (+,−,+,−), now has a completely explicit dyadic witness at **width 2^48**, using 40,024 distinct flips off the neutral reference. This is an upper bound, not a construction at the [million-width frontier](https://github.com/eliottcassidy2000/math/blob/23d5cf61bc5d5b43b56812d9a3f5aa23251ada6f/research/gilbreath-octic-million-width-signed-quartic-capacity.md).

## Compact primitive kernels

Let W=X^8 and u=W−1. On any aligned 32-slot block the signs of the neutral Thue–Morse word may be reversed together without affecting grades 0–4. A legal flip subset in a block contributes a signed polynomial whose signs are the local Thue–Morse signs up to the chosen block reversal. A unit gadget of grade k is such a polynomial whose u-coefficients below k vanish and whose coefficient of u^k is 1.

The first four gadgets use 1, 2, 6, and 12 sites in a single block. The top gadget uses 46 sites in three blocks. For a concise certificate, encode each 32-slot subset by two 16-bit masks (lower and upper half). In grade four use successive masks (6787,21340), (43900,13775), (41011,12380) with orientations +,−,+. The first two unsigned local jets start at degree 3 with leading coefficients 59 and 59, and their degree-four coefficients are 1876 and 631. After moving the second block by 32, the difference at degree four is 1876−631−32·59=−643. The third local gadget begins in degree four with coefficient +644; the sum is exactly +1. The replay checks the local jet and proves that none of its selected addresses repeats. This replaces an unbounded Bézout multiplicity by one compact exact unit.

## Dyadic radix repair

Translate a gadget to a multiple of 32·2^s and dilate its address by 2^s. Each old block becomes a disjoint collection of aligned neutral blocks. On any one new block, the high bits of the old within-block address are constant, and the remaining bit count agrees with the new local bit count, up to a constant. Thus the flip sign agreement remains valid after independently choosing the new block orientations. Replacing W by W^(2^s) multiplies the first nonzero coefficient of grade k by 2^(sk), with every lower grade still zero.

Write a grade-k residual in base 2^k. Use at most 2^k−1 translated copies at each successive dilation scale, with one common sign for the residual. All copies are disjoint by alignment. A residual R at k>=1 uses O(log(2+|R|)) gadgets and O_k((1+|R|)^(1/k)) additional pair slots, including padding, by summing a geometric series. For grade zero, use up to 16 equal-sign flips per block. Correct the grades in increasing order, so none already fixed can change.

For the known shape the prefix occupies 128 pair slots, and its required correction jet is (−24546,−1367960,−47127610,−1200829514,−24268734187) as in the eventual theorem. The replay reaches zero after 40,024 distinct signed flips. Its last reserved pair-slot index is below 34,084,860,461,056, hence padding to 2^45 pair slots with neutral blocks gives physical width 8·2^45. The large witness is encoded by the sparse signed flips and the neutral rule, never by a full-size array.

## Exact replay

```js
const ch=(n,k)=>{let a=1n;n=BigInt(n);for(let i=1n;i<=k;i++)a=a*(n+1n-i)/i;return a;};
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function gadget(a,b,shift=0,sgn=1){let t=[];for(let j=0;j<32;j++)if(((j<16?a:b)>>(j%16))&1)t.push([BigInt(j+shift),sgn*(pop(j)%2?-1:1)]);return t;}
const G=[[[0n,1]],gadget(3,0),gadget(940,0),gadget(13443,3132),[...gadget(6787,21340),...gadget(43900,13775,32,-1),...gadget(41011,12380,64)]];
for(let i=0;i<=4;i++){
 const jet=Array.from({length:5},(_,k)=>G[i].reduce((s,[j,e])=>s+BigInt(e)*ch(j,k),0n));if(jet[i]===-1n)G[i]=G[i].map(([j,e])=>[j,-e]);else if(jet[i]!==1n)throw Error(String(jet));if(jet.slice(0,i).some(Boolean))throw Error("jet");
}
const goal=[-24546n,-1367960n,-47127610n,-1200829514n,-24268734187n], rem=goal.slice(), last=[], bank=[];
let at=128n;
function put(j,e){bank.push([j,e]);for(let k=0;k<=4;k++)rem[k]-=BigInt(e)*ch(j,k);}
function align(x,m){return (x+m-1n)/m*m;}
{
 let q=rem[0],sgn=q<0n?-1:1;
 for(let r=(q<0n?-q:q);r;){let used=0;for(let j=0;j<32&&r;j++)if(pop(j)%2===0){put(at+BigInt(j),sgn);r--;used++;}
  at+=32n;
 }
}
last.push([at,bank.length,[...rem]]);
for(let k=1;k<=4;k++){
 let q=rem[k],sgn=q<0n?-1:1;if(q<0n)q=-q;let scale=1n, base=1n<<BigInt(k);
 const B=k===4?96n:32n;
 while(q){for(let i=q%base;i>0n;i--){
  at=align(at,32n*scale);for(const [j,e] of G[k])put(at+scale*j,sgn*e);at+=B*scale;
 }q/=base;scale*=2n;}
 last.push([at,bank.length,[...rem]]);
}
if(rem.some(Boolean)||new Set(bank.map(x=>x[0])).size!==bank.length)throw Error("repair");
let dy=1n;while(dy<at)dy*=2n;
if(dy!==35184372088832n||bank.length!==40024)throw Error('witness size');
console.log(last.map(([a,n])=>[String(a),n]));
```

This is a finite witness for a frozen virtual moment cancellation. It does not implement its flips on prime gaps or prove anything about the anchored wall.