# A signed sextic raises the decic width constant to 200/9

The [signed-quartic fence](https://github.com/eliottcassidy2000/math/blob/671e61c0d0c1639c530ec46dd30e640d55bb36ca/research/gilbreath-octic-signed-quartic-uniform-width-fence.md) bounds the frozen four-hole box against the entire signed bank. A degree-ten probe also supplies degree-six polynomial tests on pair slots. Five exact sextics give a uniform normalized absolute bank mean at most **9/25**, replacing 10/21 in the quartic fence.

For b pair slots, gaps x,z, and δ=(x+z+3)/(2(b−1)), a necessary decic condition is
```
8xz (1 − 12000δ²) ≤ (9/25)b + 28801 + 2(x+z+1)(1+9600δ).
```
In particular, when both gaps tend to infinity and x+z=o(b), this yields **b≥(200/9−o(1))xz**. This is a signed distinct-slot obstruction for the declared frozen probe, not a bound on consecutive prime gaps. The finite constants are intentionally loose to keep the certificate small.

## Rational tests

Normalize the pair line to [-1,1], including endpoints. Use the following triples [lo,hi,roots]. The indicated center interval is [lo/1024,hi/1024]; the monic polynomial has roots roots/128. Reflect for negative centers.
```
[[0,196,[-118,-91,-50,81,110,124]],[196,407,[-127,-117,-89,-46,89,118]],[407,669,[-118,-90,-48,2,116,127]],[669,971,[-118,-90,-48,2,52,128]],[971,1024,[-127,-115,-86,-44,4,54]]]
```
Each interval is root-free. The logarithm of the absolute value is concave there, so the minimum absolute polynomial value is at an endpoint. Exact endpoint evaluations show both that its absolute value is at least 1/50 there and that the absolute mean of q on [-1,1] is at most (9/25)|q(c)|. For Q=q/q(c), the product rule now gives |Q'|≤6·2^5·50=9600 and |Q''|≤30·2^4·50=24000. The left-endpoint Riemann sum for |Q| differs from (b−1) times its interval mean by at most 9600, and the extra right endpoint costs at most 1+2·9600 because Q(c)=1. This yields the stated absolute-bank budget.

The same box identity as in the quartic proof holds on this degree-six test: box minus lone equals full minus twice the selected slots. The box has mass 8xz and exact center c; its linear Taylor term cancels. Renormalizing the previous interval [-16,16] to [-1,1] makes the box-and-lone support radius δ. The lone total variation is at most 2(x+z+1). Applying the two derivative bounds gives the necessary inequality.

## Integer verification of all five tests

```js
const bank=[[0,196,[-118,-91,-50,81,110,124]],[196,407,[-127,-117,-89,-46,89,118]],[407,669,[-118,-90,-48,2,116,127]],[669,971,[-118,-90,-48,2,52,128]],[971,1024,[-127,-115,-86,-44,4,54]]];
const abs=x=>x<0n?-x:x, D=128n;
let prev=0;
for(const [l,r,A0] of bank){
 if(l!==prev)throw Error("gap");
 prev=r;
 const A=A0.map(BigInt);
 let P=[1n];
 for(const a of A){
   const Q=Array(P.length+1).fill(0n);
   for(let j=0;j<P.length;j++){Q[j]-=a*P[j];Q[j+1]+=P[j];}
   P=Q;
 }
 // Work in y=128 t; U is 420 times the antiderivative.
 const U=x=>P.reduce((s,a,i)=>s+a*x**BigInt(i+1)*(420n/BigInt(i+1)),0n);
 const cuts=[-D,...A,D];
 let sum=0n;for(let i=1;i<cuts.length;i++)sum+=abs(U(cuts[i])-U(cuts[i-1]));
 if(A.some(a=>8n*a>=BigInt(l)&&8n*a<=BigInt(r)))throw Error("root");
 for(let k of [l,r]){
   const q=abs(A.reduce((s,a)=>s*(BigInt(k)-8n*a),1n));
   if(sum*8n**6n*25n>q*9n*420n*2n*D)throw Error("mean");
   if(q*50n<(8n*D)**6n)throw Error("denominator");
 }
}
if(prev!==1024)throw Error("coverage");
```
