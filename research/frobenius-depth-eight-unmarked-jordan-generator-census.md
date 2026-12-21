# Eight-rung count when the Jordan generator may be renamed

At full dyadic depth eight with the repaired maximum support, allow vertex switching and affine relabeling of the marked binary address system. The linear part may now normalize the cyclic Jordan group and send J to any odd power, not just centralize the designated generator. The exact count is **4096** classes, or **2048** if global converse is also identified. No normalizer class is self-converse. This lowers [the fixed-generator census](https://github.com/eliottcassidy2000/math/blob/6173a137f25162b4fe1f0bf94e505dcc9f2d4800/research/frobenius-dyadic-clock-orientation-free-top-involution.md) by a further factor of four and extends [the converse obstruction](https://github.com/eliottcassidy2000/math/blob/453ca5bbecfad1ac89319e03e15b789b5766ec79/research/euler-frobenius-dyadic-affine-census-with-converse.md) to this larger normalizer, at depth eight only.

## Normalizer and the four-direction obstructions

Fix one high form q with parameter f=1+u. Its eight marked support copies already form one centralizer orbit. A normalizer linear map is multiplication by a unit a after substitution t↦J^k−1, k odd: the equation PJ=J^kP and the cyclic vector 1 determine it. It preserves the repaired support iff it preserves q (it preserves valuations, and the erased layer has the same q-value everywhere). Translations and powers of the original J already act trivially modulo switching. Reduce a to the smallest binary mask in its J-multiplicative orbit. The eight remaining relabelings are
```
(k,a)=(1,1),(1,67),(3,19),(3,31),(5,19),(5,31),(7,1),(7,67).
```
There are 2^15 orientations modulo switching on this fixed support. The seven nonidentity normalizer classes have no fixed orientations, with or without making them reverse the orientation. This has a short finite certificate for each: four named direction constraints cancel every variable and leave 1. The fourth constraint is needed to cancel also a putative global reversal bit. The identity does not fix an orientation after reversal either: directions 8, 29, and their sum 21 make an oriented-support triangle, and no switch reverses every edge of a triangle. Thus the result follows by division by eight, or sixteen respectively.

To check the four-direction certificates, use a bilinear cocycle C whose eight row masks are 216,72,56,24,16,0,0,0, with the low bit the constant coefficient of the address. Its square form is the canonical high form. A q-preserving relabeling P lifts to the signed extension with correction h_P(x), the quadratic with mixed coefficients C(Pe_i,Pe_j)+C(e_i,e_j), and any other lift adds a linear character. Fix the Jordan lift h_J plus the top address bit; it closes on every repaired direction orbit. Thus an orientation sign at address x is one free orbit variable plus the accumulated Jordan correction z_x. If P can fix or reverse the chart, for each x the equation is
```
v_[x]+v_[Px] + χ(x) + ε = h_P(x) + z_x + z_Px.
```
Sum over the four indicated directions. The orbit variables occur evenly, the four addresses sum to zero, and four appearances of ε cancel. The right side is one. This rules out both choices of global sign at once.

## Exact finite replay

```js
const n=8,N=256,rows=[216,72,56,24,16,0,0,0];
function mul(x,y){let a=0;while(y){if(y&1)a^=x;x=x<<1&255;y>>=1}return a}
function subst(x,s){let a=0,y=1;while(x){if(x&1)a^=y;y=mul(y,s);x>>=1}return a}
function par(x){let a=0;while(x){x&=x-1;a^=1}return a}
function C(x,y){let a=0;for(let i=0;i<8;i++)if(x>>i&1)a^=par(rows[i]&y);return a}
const q=x=>C(x,x), J=x=>mul(3,x), powers=[1];
for(let i=1;i<8;i++) powers.push(J(powers[i-1]));
function h(P,x){let b=0;for(let i=0;i<8;i++)if(x>>i&1)
for(let j=i+1;j<8;j++)if(x>>j&1)b^=C(P(1<<i),P(1<<j))^C(1<<i,1<<j);return b}
const S=Array.from({length:N},(_,x)=>x).filter(x=>q(x)&&(x&-x)!==16);
const O={},z={};let orb=0;
for(const x of S)if(!(x in O)){let y=x,b=0;
 do{O[y]=orb;z[y]=b;b^=h(J,y)^(y>>7&1);y=J(y)}while(y!==x);
 if(b)throw Error("bad Jordan lift");orb++
}
const cert={
 "1,67":[8,11,39,36], "3,19":[24,40,28,44], "3,31":[24,40,28,44],
 "5,19":[8,120,13,125], "5,31":[8,120,105,25],
 "7,1":[136,11,39,164], "7,67":[8,11,39,36]
};
let count=0;
for(let k=1;k<8;k+=2)for(let a=1;a<256;a+=2){
 if(powers.some(g=>mul(a,g)<a))continue;
 const P=x=>mul(a,subst(x,powers[k]^1));
 if(Array.from({length:N},(_,x)=>x).some(x=>q(P(x))!==q(x)))continue;
 count++;if(k===1&&a===1)continue;
 const A=cert[[k,a].join(",")];if(!A||A.length%2||A.reduce((s,x)=>s^x,0))throw Error("bad receipt");
 let odd=0n,rhs=0;
 for(const x of A){const y=P(x);if(!(x in O)||!(y in O))throw Error("bad orbit");
 odd^=(1n<<BigInt(O[x]))^(1n<<BigInt(O[y]));rhs^=h(P,x)^z[x]^z[y]}
 if(odd||rhs!==1)throw Error("no contradiction")
}
if(S.length!==128||orb!==16||count!==8||![8,29,21].every(x=>x in O))throw Error("census");
```

This is the difference between preserving a marked clock and preserving the cycle without its generator. Its finite witness is an XOR trade on a four-row mark bank, connecting the tournament K₄ readout, the named Ferrers seam, and the Euler converse test. No claim is made for arbitrary non-affine relabeling.
