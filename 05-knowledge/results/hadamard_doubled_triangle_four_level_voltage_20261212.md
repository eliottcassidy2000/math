# A four-level arithmetic test for doubled-triangle voltage covers

[Shannon's quinary quadric](https://github.com/eliottcassidy2000/math/blob/9a640f553a1b1af89a6e0dded2a140560ebf982d/05-knowledge/results/hs_sylow_voltage_carrier_quinary_quadric_20261212.md) has orders 2 and 4 on the individual cyclotomic packets. Keep the base graph fixed and vary the residue field. For every prime p>=7 and every connected regular elementary-abelian cover with deck group F_p^r, there are exactly four *possible* packet orders: **2, 4, 6, 8**. All four occur (not necessarily at the same prime). The last test is a cubic splitting plus a square test. These are orders of the local twisted determinant at a cyclotomic uniformizer, not claims about the Smith exponents of a whole cover.

## Algorithm

Gauge the edge banks to (0,a),(0,b),(c,d) at a nonzero character, as in the linked quinary proof. Put u=(a,b,c-d), s=(a-b+c+d)/2, and let S,P,R be the three elementary symmetric polynomials in u_1^2,u_2^2,u_3^2. Test, in order:

| First nonzero reading | Order |
|---|---:|
| 6S+8s^2 | 2 |
| P | 4 |
| 2S^3+3R | 6 |
| none of these | 8 |

At 7 and 17 the last branch is empty. Let N_j count projective directions with packet order at least j, in the rank-r row space of the gauge matrix. The spanning-tree valuation is

`2(p^r-1)/(p-1) - r + 2(N_4+N_6+N_8).`

The first cut is a quadric of determinant square class 3, and the next cut tests the pairings of the three squared coordinates. In particular, if the quadric is split, a projective line contained in it is counted in its entirety; no secant/tangent approximation is needed.

## Proof of termination and arithmetic interpretation

Let M_k be the negative coefficient of t^k times k! in the twisted determinant with z=exp(t), for even k. Expanding the three-by-three determinant gives

`M_k = 8 sum_i u_i^k + 16 E[(s+(eps_1 u_1+eps_2 u_2+eps_3 u_3)/2)^k]`,

where the epsilons are independent uniform signs. The constant vanishes and odd terms cancel. In order 2 this yields 6S+8s^2; on its zero locus the order-4 moment is -12P. Expanding in order 6 on the same quadric gives 24S^3-66SP+36R. Thus on the further cut P=0 the order-6 moment is 12(2S^3+3R).

If all three readings vanish, S cannot be zero: then s=P=R=0 and all three squared coordinates are roots of x^3, so the character vector is zero. Divide the squared coordinates by S. Their power sums in degrees 1 through 4 are 1,1,-1,-5/3, because their elementary symmetric data are 1,0,-2/3. The normalized sign-sum moments in orders 2,4,6,8 are 1,1,-31,-509/3, respectively (expand the independent signs). Substituting with s^2/S=-3/4 gives **M_8=136 S^4**. This is nonzero away from characteristic 17.

Equivalently, because s is nonzero, the three squared coordinates divided by s^2 must be the roots, with multiplicity, of `81x^3+108x^2-128`, and all roots must be squares in the ground field. Conversely taking square roots of those three values, with s=1, gives the deepest packet. At 7 the roots are 2 and 3 with 3 nonsquare; at 17 they are 2,11,14 with 11 nonsquare. This avoids using order-eight factorials at 7. Away from 7, the normalized cubic `x^3-x^2+2/3` has discriminant -28/3; a necessary reciprocity check for an order-eight packet is (-21/p)=1. Splitting and the square tests still have to be imposed.

To read valuations, use t=log(1+pi) truncated through the claimed order with pi=z-1. The needed factorials are prime-to-p in every case that occurs. A lower nonzero integral coefficient that vanishes modulo p can only contribute at order at least (p-1)+2. This is greater than 8 for p>=11, and greater than 6 for p=7. Thus the four readings give the exact valuations. Each projective direction contributes a cyclotomic norm with that order. The trivial character contributes 36/(3 p^r) to the tree product, costing r digits for p>=7. This proves the formula.

## Exact examples

At 7 the row plane spanned by (0,0,5,4),(1,0,0,0) has six order-2, one order-4, and one order-6 packets, hence tree valuation 20. At **439** the row plane spanned by (372,295,300,64),(1,0,0,0) has 438 order-2, one order-4, and one order-8 packets, hence tree valuation **886**. At the deepest direction s=1 and the normalized squares are 99,103,382.

This replay checks the two examples directly by expanding the determinant at z=1, without the moment formulas.

```js
function checkedOrder(p,[a,b,c,d]){
 const M=BigInt(p),m=x=>(x%M+M)%M;
 const X=[0,a],Y=[c,d],Z=[0,b], terms=new Map([[0,64n]]);
 const put=(j,k)=>terms.set(j,(terms.get(j)||0n)+k);
 for(const L of [X,Y,Z])for(const x of L)for(const y of L)put(x-y,-4n);
 for(const x of X)for(const y of Y)for(const z of Z){put(x+y-z,-1n);put(z-x-y,-1n);}
 const bin=(n,k)=>{let r=1n;for(let j=1;j<=k;j++)r=r*(BigInt(n-j+1))/BigInt(j);return r;};
 for(let k=0;k<=Math.min(8,p-1);k++){
  let s=0n;for(const [e,w] of terms)s+=w*bin(e,k);
  if(m(s))return k;
 }
 throw Error("higher ramification precision needed");
}
for(const [p,v,expected] of [[7,[0,0,5,4],{"2":6,"4":1,"6":1}],[439,[372,295,300,64],{"2":438,"4":1,"8":1}]]){
 let H={};for(const w of [[1,0,0,0],...Array.from({length:p},(_,k)=>[(v[0]+k)%p,...v.slice(1)])]){
  const j=checkedOrder(p,w);H[j]=(H[j]||0)+1;
 }
 if(JSON.stringify(H)!==JSON.stringify(expected))throw Error(JSON.stringify(H));
}
```
