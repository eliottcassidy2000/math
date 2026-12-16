# Moore-57: no isolated nonspanning double-star component

Conditional on a degree-57 Moore graph and the balanced marking model, use the [local carry and single-shore Gram screen](https://github.com/eliottcassidy2000/abstract-structures/blob/2c15c2072179c910d80c511e1803c342c87a03d9/abstract-concepts/moore57-double-star-leaf-budget-and-small-tree-veto.md). Its first remaining isolated nonspanning double star had k=7 and l=5 leaves. The **cross-shore** equations of the same commutator exclude it. With both shore planes and their sibling-contrast kernels included, (14,8) is the first candidate left by the local integrality tests. The spectral interval then excludes it **and all other remaining size profiles**. The carry is local; odd exchange counts in other components are not assumed away.

## The missing block of the commutator

Keep the upstream notation: A the symmetric signed compression, G=56I−A−A², α>0 the common leaf-edge correlation, β>0 the center correlation, γ=1−α², η=1−β². Use the same sign gauge and let h_L,h_R be the leaf/center leakage pairings. Denote the two orthonormal planes by (normalized left leaf sum, right center) and (normalized right leaf sum, left center). They are individually G-invariant, with blocks
```
G_L = [[kγ, √k h_L], [√k h_L, lγ+η]]
G_R = [[lγ, √l h_R], [√l h_R, kγ+η]].
```
Let S be the integer sum of the kl clean signs from left leaves to right leaves. The block of A mapping the right plane into the left is
```
M = [[S/√(kl), √k α], [√l α, β]].
```
Since AG=GA, we have G_L M=M G_R, regardless of coupling of A to the rest of the graph. The bottom-right entry alone gives
```
α(k h_L−l h_R) = (k−l)γ β.
```
Equivalently, two symmetric blocks of equal trace and different determinant would have disjoint spectra and force M=0, impossible since β>0.

At (k,l)=(7,5) the previous tests leave α=1/7, β=5/7 and u=+1. The left siblings all have six negative signs each, and the right siblings no negative signs. Thus the single-shore equations force 49h_L=−12 and 49h_R=30. In the new identity, after multiplication by 343, the left side is −234 and the right side is 480. No completion can fix that.

## The sibling kernels give another exact parity veto

Use the local carry and all four entries of G_L M=M G_R, with the additional conditions |S|≤kl and S≡kl mod 2. The finite replay leaves 28 size profiles and 84 parameter tuples, every one with α=β, h_L=h_R=γ and S=0. In each surviving tuple the two Gram blocks have determinant klγ²>0. Hence both planes lie in the image of G. The upstream sibling differences are in the kernel of G, which is A-invariant. Therefore every row sum and every column sum of the k×l cross-shore clean-sign array is constant: for instance an A-image of a left sibling contrast is perpendicular to the normalized right leaf sum. Since S=0, all these sums must be zero. A ±1 row or column summing to zero has even length, so both k and l must be even. This lowers the 28 profiles to 16, of which (14,8) is the smallest.

## The spectral interval eliminates the final 16

From G=56I−A−A²≥0, every eigenvalue of A lies in [−8,7]. For all remaining profiles the right-shore single-plane equation, with h_R=η=γ, gives the normalized right leaf sum Rayleigh quotient A_R=u(k−l+1). In the replay every remaining tuple has either (k−l,u)=(8,−1) or (6,+1). The first case gives A_R=−9. The second gives A_R=7, which would force the right leaf sum to be an eigenvector of A at its top spectral bound. But its coordinate at the left center is −u√l≠0. Both cases are impossible. Thus no isolated nonspanning double star remains. The spanning case is outside the local carry argument.

## Integer replay

The carry conditions and separate shore screen are those of the linked note and its addendum, including the possibility of even leaf numerator on even shores. L,R below are 49h_L,49h_R. The mixed component is nonspanning, so k+l≤54.

```js
function shore(n,m,sign,a,t){
 const g=49-a*a,h=49-t*t,R=new Set;
 const residue=(4*m)%7;
 if(residue>=n)return [];
 const max=residue+7*Math.floor((n-1-residue)/7);
 for(let sum=n*residue;sum<=n*max;sum+=7)if(sum%2===0){
 const avg=n*(n-1)-2*sum, rhs=n*sign*((n-m)*g-h);
 for(let H=-Math.floor(Math.sqrt(g*h));H*H<=g*h;H++)
  if((H+a*t-7)%14===0&&avg*H===rhs)R.add(H);
 }
 return [...R];
}
function scan(){
 const old=new Set,det=new Set,sel=new Set,all=new Set,W=[];
 for(let l=1;l<=27;l++)for(let k=l;k+l<=54;k++)
 for(const a of [1,2,3,4,5,6]) if(a%2||!(k%2||l%2))
 for(const t of [1,3,5])for(const u of [-1,1]){
 const g=49-a*a,h=49-t*t;
 if((t+(k-l)*a*u)%7!==0)continue;
 for(const L of shore(k,l,u,a,t))for(const R of shore(l,k,-u,a,t)){
   const key=k+','+l; old.add(key);
   if((k-l)*g*h-k*L*L+l*R*R===0)det.add(key);
   if(a*(k*L-l*R)!==(k-l)*g*t)continue;
   sel.add(key);
   for(let S=-k*l;S<=k*l;S+=2){
    if((k-l)*g*S!==k*l*a*(R-L)||k*L*t!==S*R+k*a*h||S*L!==l*t*R-l*a*h)continue;
    all.add(key);W.push([k,l,a,t,u,L,R,S]);
   }
 }
 }
 return {old:[...old],det:[...det],sel:[...sel],all:[...all],W};
}
const z=scan();
if(String([z.old.length,z.det.length,z.sel.length,z.all.length,z.W.length])!=="78,28,28,28,84")throw Error("counts");
if(z.W.some(([k,l,a,t,u,L,R,S])=>a!==t||L!==49-a*a||R!==L||S!==0))throw Error("parameters");
const fits=z.all.map(s=>s.split(",").map(Number)).filter(([k,l])=>k%2===0&&l%2===0);
fits.sort((a,b)=>a[0]+a[1]-b[0]-b[1]||a[0]-b[0]);
if(fits.length!==16||String(fits[0])!=="14,8")throw Error(JSON.stringify(fits));
for(const [k,l,a,t,u] of z.W)if(k%2===0&&l%2===0)
 if(!((k-l===8&&u===-1)||(k-l===6&&u===1)))throw Error("Rayleigh");
```

## Spanning case: the carries follow from the odd sum of the shores

The spanning tree has k+l=55 and a disconnected far graph (both centers are isolated there). Nevertheless the two carry digits vanish using only equations within this double star. For either digit, put z_e=e_ij mod 2 at the first stage, and z_e=e_ij/2 mod 2 at the second stage after establishing the first. For each vertex i let d_i be the sum of its incident digits. For any pair with no common mixed neighbor the [two-carry route identity](https://github.com/eliottcassidy2000/math/blob/4e9fe245e817e5e810066aab472bf02dec2ceedb/research/moore57-balanced-matchings-two-carry-parity-gate.md) says z_ij+d_i+d_j=0, with z=0 on nonedges.

- Applying it to all opposite leaf pairs forces one common leaf-edge digit z.
- Applying it to a leaf and its own center forces that center's incident sum zero, since the leaf digit occurs twice.
- Applying it to the center pair now forces the center-edge digit zero.
- Hence kz=lz=0 in F₂, and k+l=55 is odd. Thus z=0.

This proof applies successively to both digits without any far-graph connectivity or unrelated carry assumption. So all exchange counts are divisible by four, and α,β have odd numerators over seven. The same cross-shore replay now applies with k+l=55 and only odd a. It leaves only (28,27), with α=β, h_L=h_R=γ, S=0, and a∈{1,3,5}. Its Gram blocks have positive determinant, so the sibling-contrast argument forces both shore sizes even. Their odd sum contradicts this.

For the spanning-only replay, change `k+l<=54` to `k+l<=55` in the preceding code and replace its assertions by:
```js
const span=scan().W.filter(([k,l,a])=>k+l===55&&a%2===1);
if(JSON.stringify(span)!=="[[28,27,1,1,-1,48,48,0],[28,27,3,3,-1,40,40,0],[28,27,5,5,-1,24,24,0]]")
 throw Error(JSON.stringify(span));
```
Together the two cases rule out **all double-star components**, spanning or not, in this balanced-marking model. They do not rule out the Moore graph.
