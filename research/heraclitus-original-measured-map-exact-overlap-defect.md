# The exact overlap defect in the original measured map inequality

December 19, 2026. Follow-up to the [two-sided scalar-stability trace](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b4d650a91c5db3ae48a2c4c45ffd61ea10ecc7c5/research/heraclitus-original-scalar-stability-sharp-two-sided-modulus.md). This time the relevant loss is not distance to an invariant subspace: it is the loss of **intersection information when one passes two marked subspaces through the same matrix**.

## Original dependencies and reading edition

- [Original M87874, lines 39–55](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M87874.lean#L39-L55): `v817723` is relative size under image/preimage; `w399684` says the preimage of the image can be replaced by adding the kernel to the observed subobject. `w865360` gives the exact one-direction loss for nested subobjects.
- [Original M87874, lines 103–117](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M87874.lean#L103-L117): `w462199` identifies relative size on inclusions as a dimension difference, and `w751202` proves the two-sided map-plus-kernel distance inequality, with a meet inclusion as its only possible slack. Its rank-nullity input is [M96269.w361357](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M96269.lean#L45-L56).
- [Reading edition, lines 45–73 and 109–123](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/8e2ccc599a3c57fd94fcc6dfe50b3b353cc9c50a/Edition/P/Auxiliary/R/RelativeSizeCalculusDimension.lean#L45-L123): `rel_map_eq_rel_comap`, `rel_map_map`, `rel_eq_rel_map_add_rel_kernel`, and `dist_map_add_dist_kernel_le`. The last remains an inequality in the pinned edition; the equality below is an extraction, not a claim that the source already defines the quotient, and not a standalone Lean build.

## Extraction: where the slack is

Let T be an admitted matrix, K its kernel, and δ(A,B) its symmetric valued-lattice distance. Write size for the original finite real-valued dimension. Then

    δ(A,B) = δ(TA,TB) + δ(A∩K,B∩K) + 2ρ,
    ρ = size(TA∩TB) − size(T(A∩B)).

In the valued lattice the distance is size(A+B)−size(A∩B). Apply the source rank-nullity identity to A+B and A∩B and use T(A+B)=TA+TB. The kernel terms combine into δ(A∩K,B∩K) plus the kernel gluing defect

    size((A+B)∩K) − size((A∩K)+(B∩K)).

That defect equals ρ: use modular dimension on A,B and on TA,TB, then rank-nullity on A,B,A+B,A∩B. Nonnegativity is the meet inclusion; strict dimension shows equality in the original inequality holds exactly when T(A∩B)=TA∩TB.

For ordinary vector spaces there is a canonical witness, not just a scalar identity. The quotient
`(K∩(A+B))/((K∩A)+(K∩B))`
is isomorphic to `(TA∩TB)/T(A∩B)`: write k=a−b, send it to Ta=Tb modulo the genuine common image, and check the two choices and the kernel. Thus recording injectivity on each marked part is insufficient. In the two-bit matrix fixture T=(1,0), A=span(e₁), B=span(e₁+e₂), both restrictions are injective, both images are the same, and the overlap defect is 1. The original distance 2 is lost entirely. This is a local matrix-registration mechanism, not a geometric or Frobenius gluing theorem.

## Finite independent check

The JavaScript below checks 131,072 triples of a binary 3×3 map and two subspaces. The defect is positive in 14,406 of them.

```js

const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const dim=x=>Math.log2(pc(x));
const U=Array.from({length:256},(_,i)=>i).filter(S=>(S&1)&&Array.from({length:8},(_,i)=>i).every(x=>!(S>>x&1)||Array.from({length:8},(_,i)=>i).every(y=>!(S>>y&1)||(S>>(x^y)&1))));
const delta=(A,B)=>dim(A)+dim(B)-2*dim(A&B);
let pairs=0, strict=0;
for(let code=0;code<512;code++){
 const c=[code&7,code>>3&7,code>>6&7],T=x=>c.reduce((v,y,i)=>x>>i&1?v^y:v,0);
 const map=S=>Array.from({length:8},(_,i)=>i).reduce((v,x)=>S>>x&1?v|(1<<T(x)):v,0);
 const K=Array.from({length:8},(_,i)=>i).reduce((v,x)=>T(x)===0?v|(1<<x):v,0);
 for(const A of U)for(const B of U){
  const TA=map(A),TB=map(B),m=dim(TA&TB)-dim(map(A&B));
  if(delta(A,B)!==delta(TA,TB)+delta(A&K,B&K)+2*m||m<0)throw Error("identity");
  pairs++; if(m>0)strict++;
 }
}
console.log({subspaces:U.length,maps:512,pairs,strict});

```
