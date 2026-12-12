# The T=1 norm chart is three axes, with exact product disks at their intersections

The [T=9 cube-fiber count](hadamard_sunrise_twisted_cube_torus_residue_fiber_20261212.md) has a complementary local model at T=1. Fix q odd and d∈Z_q^×. As before use the marked chart Σa_i=dΠa_i, dΣ_(i<j)a_i a_j=T. If (−d/q)=−1 there is no residue triple when T≡1. If (−d/q)=1 there are exactly 6(q−2) regular ordered residue triples and six singular ones; each of the six singular disks is an exact split product, not just an approximate tangent cone.

## Proof and exact coordinates

The scaled polynomial is X³−AX²+X−A=(X²+1)(X−A). If −d is nonsquare, the two fixed roots cannot both be in the unscaled rational residue field. If −d is square, choose h∈Z_q with d h²=−1 and set a_i=h b_i. The residue triples are exactly permutations of (1,−1,z), with z arbitrary. For z≠±1 all are distinct and the same gradient subtraction as in the T=9 chart gives rank two; for z=±1 there are only three permutations each. The gradient at each of these six points has rank one.

In the marked integral chart the entire pair of equations can be written
```
 Π(1+b_i) = Π(1−b_i) = 1−T.
```
This follows by expanding the two signs and using Σb_i+Πb_i=0 and T=−Σ_(i<j)b_i b_j. Near (1,1,−1), the first equation solves exactly as b3=−(b1+b2)/(1+b1 b2), with denominator a unit. Put u=1−b1, v=(1−b2)(1−b3). Then both u,v lie in qZ_q and 1−T=uv. These coordinates have exact inverse on the whole disk: if b1=1−u, then v=(1−b2)(1+b1)(1+b2)/(1+b1 b2); its derivative in b2 is −2 modulo q. For each fixed b1, Hensel gives unique b2≡1 mod q for every v∈qZ_q, also at finite depth. The mirror singular disk uses plus signs, and permutations handle all six. Thus the product form follows from the original coordinates; it does not require a formal Morse-lemma change of geometry.

## Count at depth n

For j=v_q(1−T)<n, each singular disk gives max(0,j−1)(q−1)q^(n−1) solutions modulo q^n. Indeed the u-valuation can be any i=1,…,j−1; once it is chosen, v is determined modulo q^(n−i) and gives q^i lifts. For j≥n the count is [(n−1)(q−1)+1]q^(n−1): the u=0 class gives q^(n−1) choices, and there is one contribution (q−1)q^(n−1) for each i=1,…,n−1. Each regular residue triple contributes q^(n−1), independently of the chosen lift of T. Therefore adding six identical product counts to 6(q−2)q^(n−1) gives the entire marked mod-q^n fiber.

```js
const mod=(x,p)=>(x%p+p)%p;
for(const p of [3,5,7,11,13,17,19]){
 for(let d=1;d<p;d++){
  const split=Array.from({length:p},(_,i)=>i).some(i=>mod(d*i*i+1,p)===0);
  let regular=0,node=0;
  for(let x=0;x<p;x++)for(let y=0;y<p;y++)for(let z=0;z<p;z++){
   if(mod(x+y+z-d*x*y*z,p)||mod(d*(x*y+y*z+z*x)-1,p))continue;
   if(x===y||y===z||x===z)node++;else regular++;
  }
  if(regular!==(split?6*(p-2):0)||node!==(split?6:0))throw Error([p,d,regular,node]);
 }
}
for (const p of [3,5,7]) for(const n of [1,2,3]){
 const q=p**n,R=Array(q).fill(0);
 for(let u=0;u<q;u+=p)for(let v=0;v<q;v+=p)R[u*v%q]++;
 for(let c=0;c<q;c++){let j=0,t=c;while(j<n&&t%p===0){j++;t/=p;}
  const expected=j<n?Math.max(0,j-1)*(p-1)*p**(n-1):((n-1)*(p-1)+1)*p**(n-1);
  if(R[c]!==expected)throw Error([p,n,c]);
 }
}
console.log("all twists in seven residue fields and all product targets through depth three pass");
```
