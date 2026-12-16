# Cropping the original square-class Pell decoder

Keep the [thirteen center products and one exceptional square-scaled product](https://github.com/eliottcassidy2000/abstract-structures/blob/486ac257769b0b6fa9b1ed22f48e64e34d547507/abstract-concepts/collatz-original-quarter-phase-fourteen-distinct-products-pell.md) unchanged. The fourteen-report decoder still works with the following smaller asymptotic square radii along suborbits, with v=6144T+1:
```
plus   R/v → 2124·10080/10223 = 2094.289347…
minus  R/v → 13051085/6145    = 2123.854353…
```
The original limiting radius was 2124v on both rails. These limits are optimal **in the inherited factor-split menu for this fourteen-row profile**. This does not exclude a different seed, a varying factor split, or a different profile with smaller radius. The two suborbits need not synchronize.

## Separate the product from its coordinates

Write U=2124v+j−2124 and N=Uv. Each center product is qN with q=y/4 a positive integer. Use physical coordinates
```
(U r/s, q v s/r),
```
where r,s can be taken coprime. To inherit integrality from the T=1 seed (U₀,v₀), require s|U₀ and r|qv₀. These are necessary and sufficient for this fixed ratio at the seed. They are preserved along the Pell suborbit by imposing v≡v₀ modulo a common multiple of all r,s. This is legitimate: in the Pell source's congruence on X, multiply the modulus by that additional multiple, then take a positive power of the original norm-one unit acting trivially on the enlarged modular pair. The seed stays in the same square class and the quotient rows do not change at all.

The normalized radius for one center row tends to max(2124r/s,qs/r). The finite divisor census minimizes this separately for each row. It is valid to do so independently, since the products are already distinct and all the selected congruences have the same seed. The plus bottleneck is y=8064, where r=10080 and s=10223 give the minimizing ratio. On minus the bottlenecks are y=7544,7708,7316; choosing r=qv₀ and s=U₀ on each puts the second coordinate at (U₀/v₀)v.

The exceptional row needs no new surgery. Its original square factorization is (Az,Bz) with A≤B and y=5546. Its normalized squared radius tends to 5546·2124 B/(4A), strictly below either corresponding bottleneck squared in the replay. Thus the exception supplies the necessary additional read but does not set the crop. All products keep their old twenty codewords; these are still fourteen distinct fault owners and one wrong report is corrected. Unlike the [exact finite fixed-profile crop](https://github.com/eliottcassidy2000/math/blob/4b19a670d87ed83daa25eeef14c1e0700773c05a/research/collatz-quarter-phase-fourteen-fixed-profile-exact-crop.md), this trades no quotient windows and works on a Pell subsequence.

## Exact divisor replay

Allowing unreduced r,s in the search does not add any new ratios: after cancellation they still divide the same respective stock factors. Fractions are compared by integer cross-multiplication.
```js
const L=2124n,V=6145n, Y=[2624,7544,7708,5704,5828,7316,3612,6192,7224,8064,7488,6136,7176];
const divs=(n)=>{const out=[];for(let d=1n;d*d<=n;d++)if(n%d===0n){out.push(d);if(d*d!==n)out.push(n/d);}return out;};
const less=([a,b],[c,d])=>a*d<c*b;
const eq=([a,b],[c,d])=>a*d===c*b;
const max=(a,b)=>less(a,b)?b:a;
for(const [j,A,B,num,den,live] of [
 [4915n,10531456n,10561427n,2124n*10080n,10223n,[8064]],
 [1229n,10515350n,10574617n,13051085n,6145n,[7544,7708,7316]]
]){
 const U=L*(V-1n)+j,D=divs(U);
 let cap=[0n,1n], binding=[];
 for(const y of Y){
  const q=BigInt(y)/4n;let best;
  for(const r of divs(q*V))for(const s of D){
   const z=max([L*r,s],[q*s,r]);if(!best||less(z,best))best=z;
  }
  if(less(cap,best)){cap=best;binding=[y];} else if(eq(cap,best))binding.push(y);
 }
 if(!eq(cap,[num,den])||binding.join()!==live.join())throw Error('wrong crop');
 if(!less([5546n*L*B,4n*A],[num*num,den*den]))throw Error('exception sets crop');
}
```
