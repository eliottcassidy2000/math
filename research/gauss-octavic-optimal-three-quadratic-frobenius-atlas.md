# An optimal three-chart Frobenius atlas for the signed octavic quartic

The [signed companion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/31ba709745232ffb3e3a19d772f615ee369c0564/sources/octavic-signed-marked-quartic-good-reduction.md) is separable and retains all four marked roots at good primes. The [shared integral order](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0968ef3ce0839dda9548ea847d223c5ca333ce70/sources/octavic-one-marked-quartic-order-two-operators.md) aligns them with the height coordinate. These facts do not imply that a single rational Frobenius lift exists at every prime. Here is the exact obstruction and a replacement with three quadratic overlap charts, without adding any good-prime exclusions. This is a finite marked atlas, not a universal shtuka.

## The single-rational-lift obstruction

Let A be a finite étale Q-algebra, L its splitting field, and G the faithful image on its geometric points. At a prime good for the order and unramified in L, a Q-algebra endomorphism lifting all the residue Frobenius maps at p exists exactly if the Frobenius conjugacy class in G is central. Indeed a rational endomorphism gives a G-equivariant permutation: the reduction is invertible, and specialization identifies the full geometric set at good primes. On that set the desired permutation is the action of a Frobenius element g or its inverse (depending on conventions). It is G-equivariant precisely when g is central, by faithfulness. Conversely a central g gives the equivariant permutation and hence the rational automorphism. At any good order its local matrix is integral by étale lifting. This is the good-prime specialization of the general [Borger–de Smit finite étale Λ-ring obstruction](https://arxiv.org/abs/0801.2352); the exact density follows by [Chebotarev](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf#page=6).

In the signed octavic D4 branch the density is 1/4. Even enlarging the chart by a finite étale Q-algebra into which it injects cannot raise the density above 1/4, if the enlarged endomorphism must lift Frobenius on every component at p: its splitting group surjects onto D4, and its center maps into the center. This includes the full nonabelian splitting field viewed without a chosen prime. It does **not** preclude the usual decomposition-group Frobenius at one chosen prime.

## The three marked quadratic charts and their exact operators

Let the signed roots be ±u,±v; put Σ=u²+v²=2−2β, δ=u²v²=9−2β, Δ=β²−8, D=v²−u² and r=uv. Then (D²,r²)=(4Δ,δ). Let a flip u alone and s interchange u and v, carrying their signs; the remaining noncentral class is the rotation as. The odd interpolation polynomials in the four-dimensional chart are:
```
a:   (2Z³−Σ Z)/D
s:   (Σ Z−Z³)/r
as:  ((Σ²−2δ)Z−Σ Z³)/(rD)
```
Negatives give the other member of each noncentral class, and ±Z give the center. Evaluation at ±u,±v verifies the formulas and the composition law modulo the signed quartic. Coefficients are integral at any prime away from the denominator of β and 2Δδ; p-adic differential saturation is unnecessary for this good-prime claim.

In general the unique degree-less-than-four interpolator P_g with P_g(z_i)=z_(g i) is sent by h to P_(hgh⁻¹). Since the action is faithful, the coefficient field is exactly L^(C_G(g)). Thus the three fields are **Q(√Δ), Q(√δ), Q(√(Δδ))**, and each is necessary for the particular noncentral operator. Their common compositum is the minimal coefficient field for every operator. At a prime with selected Frobenius g the corresponding quadratic splits, and choosing its local embedding gives an integral rank-four Frobenius lift: all four marked evaluations agree with raising to the p-th power after reduction. At a central prime no auxiliary choice is needed. No two of the three quadratic charts cover all good rational primes, since each of the three noncentral conjugacy classes has density 1/4 and has its own centralizer. The common biquadratic coefficient field is not a promise that native Frobenius at all its primes lies over rational p with residue degree one.

The transport has an unavoidable order effect even if one chooses an arbitrary representative of each rational Frobenius class: no quarter-turn commutes with a reflection. Hence no choice globally turns these marked cubic maps into commuting rational-prime Adams maps; keeping the ordered composition resolves the local read without replacing it by such a family. The commutator is the central sign flip, not invisible on the signed slots.

For the explicit even address β=2, the three fields are Q(i), Q(√5), Q(√−5). Primes 13, 11, 3 respectively exhibit the flip, swap, and quarter-turn. The replay compares all cubics to Z^p mod the signed quartic Z⁴+2Z²+5 for every good prime below 200.

```js
function run(p){
 const mod=a=>((a%p)+p)%p;
 function mul(a,b){const u=Array(7).fill(0);for(let i=0;i<4;i++)for(let j=0;j<4;j++)u[i+j]=mod(u[i+j]+a[i]*b[j]);while(u.length>4){const c=u.pop(),i=u.length-4;u[i]=mod(u[i]-5*c);u[i+2]=mod(u[i+2]-2*c)}return u;}
 const x=[0,1,0,0];let f=[1,0,0,0];for(let i=0;i<p;i++)f=mul(f,x);
 const sq=d=>Array.from({length:p},(_,i)=>i).find(i=>mod(i*i)===mod(d));
 const inv=d=>Array.from({length:p},(_,i)=>i).find(i=>mod(i*d)===1);
 const opts=[[0,1,0,0],[0,p-1,0,0]],types=['center','center'];
 for(const [D2,a,b,type] of [[-16,2,2,'flip'],[5,-2,-1,'swap'],[-80,-6,2,'rotation']]){
  const d=sq(D2);if(d!==undefined){for(const sign of [1,-1])opts.push([0,mod(sign*a*inv(d)),0,mod(sign*b*inv(d))]),types.push(type);}
 }
 const k=opts.findIndex(z=>z.every((v,j)=>v===f[j]));if(k<0)throw Error([p,f]);
 return types[k];
}
for(let p=3;p<200;p+=2){if(p===5||Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(q=>p%q===0))continue;run(p);}
if(run(3)!=='rotation'||run(11)!=='swap'||run(13)!=='flip')throw Error('marked examples');
console.log('44 good primes p < 200 and all three noncentral cases');
```

[Source reconstruction crosswalk](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d91ca67a10c1f4e795472fe3b19aa8ef709c708a/sources/gauss-octavic-optimal-three-quadratic-frobenius-atlas.md).
