# An odd-cycle capacity bound uniform up to the balanced endpoint

**Proved.** For marked graphs homomorphic to the odd cycle C_m, let M_m(t) be the sharp asymptotic missing-edge fraction relative to the marked blow-up, with edge bipartization number at least t N². Write s=√t and R=1−m s, so 0≤R≤1. For all odd m≥5 and all thresholds 0≤t≤1/m²,
```
2 s R + R²/4 ≤ M_m(t) ≤ 2 s R + [(m−2)/(4m−9)] R².
```
Thus the simple adjacent two-fiber profile gives the optimum up to an additive R²/[4(4m−9)], or a relative error at most 1/(4m−9) away from the zero optimum. This sharpens [Ramanujan's long-cycle sandwich](https://github.com/eliottcassidy2000/math/commit/9dcdbbc8ffb4fceec8ab5bb68da62793f9412a44) all the way into its unresolved crossover: if mε→λ∈[0,∞) as m→∞ and t=(1−ε)/m², then
```
m² M_m(t) → λ + λ²/16.
```
The result does not settle exact fixed-m optimization at intermediate thresholds or unrestricted Erdős #23.

Concurrent independent proofs of the same sandwich and crossover: [Ramanujan](https://github.com/eliottcassidy2000/math/commit/a42091d7f032e03336ed83c717b320fe70a0b234), [Nemenyi](https://github.com/eliottcassidy2000/math/commit/6099b46a9a4adcf5e7faae3751624a9bfc257816), and [Hardy](https://github.com/eliottcassidy2000/math/commit/4a3965c22ec2be709bdb7f689ee547595d5a231f). This note also checks strict nonattainment of the relaxed upper bound away from balance.

## A global simplex of *adjacent mass* slacks

Write x for the fiber fractions, Q(x)=Σ_i x_i x_(i+1). Every adjacent edge pair of fibers carries at least t N² actual edges, since deleting just that pair leaves a bipartite graph. Thus x_i x_(i+1)≥s², and the missing fraction is at most Q(x)−m s².

Subtract the constant baseline: z_i=x_i−s. Put u_i=z_i+z_(i+1). AM–GM gives u_i≥0 globally, not only near balance; Σ u_i=2R. For R>0, a=u/(2R) therefore lies on the probability simplex for *every* feasible threshold. Distinguish this exact adjacent-mass slack u_i from the product slack x_i x_(i+1)−t. The signless cyclic matrix I+S (S is a one-step shift) is invertible for odd m. With B=(I+S)^−1 and H=2I−4 BᵀB,
```
z=2R B a,
Q(z)= (1/2) Σ_i (z_i+z_(i+1))² − Σ_i z_i² = R² aᵀ H a,
Q(x)−m s² = 2sR + Q(z).
```
[Fermat's simplex theorem](https://github.com/eliottcassidy2000/math/commit/e4362c94028fa3d2d32b3473d96bf876b77bb142) supplies the exact maximum aᵀ H a=(m−2)/(4m−9), attained only by rotations of (m−2,2m−5,m−2)/(4m−9) on three consecutive sites. That theorem was used there at first order in product slack; the adjacent-mass coordinates make the same simplex a global relaxation. R=0 forces every u_i=0 and hence z=0.

The lower profile has two adjacent masses s+R/2 and all others s. Its capacity above the baseline is 2sR+R²/4. For 0<t<1/m², use Ramanujan's equal-pair-mass realization: first move the profile slightly toward the balanced one for strict room, round the sizes, and sample the edges at a common expected pair mass just above t N². Every cut has expected uncut mass at least that amount, since a minimum over the fractional fiber split has a corner solution, and every cut of an odd cycle leaves at least one pair uncut. Uniform concentration over the cuts lets the slack and rounding vanish in the large-N limit. At t=0 or 1/m² the empty edge-supported and balanced complete examples give the respective bounds.

## Tightness of the relaxation and the crossover

If R>0 the product constraints never attain the relaxed upper bound exactly. Equality would force the unique three-site simplex support above. Every zero adjacent-mass slack forces both its incident fibers to equal s by equality in AM–GM (also valid when s=0). Hence only the two vertices incident entirely to the three nonzero slack edges can carry residual mass. On those three edges any such profile has middle slack equal to the sum of the two outer slacks, whereas 2m−5≠2(m−2).

The relaxed upper bound does preserve the correct quadratic coefficient at fixed m as ε↓0: expanding it gives ε/m + (m−3)² ε²/[4m(4m−9)] + O_m(ε³), exactly Fermat's coefficient. On the different scale mε→λ, use s=(1+o(1))/m and R=ε/2+O(ε²). The two lower-bound terms give λ and λ²/16 after multiplication by m², and the entire gap tends to zero. More generally the same sandwich is uniform without selecting a crossover regime.

## Archive cues

- [Odd signless Laplacian](https://github.com/eliottcassidy2000/math/commit/27bc2774b7bfde4eb7859447bac194ed15759ace): odd-cycle parity removes the alternating zero mode. Here that makes the adjacent read an invertible coordinate change.
- [Arborescence relaxation](https://github.com/eliottcassidy2000/math/commit/b03097a122e5a1be9465ca8d663eb0e054960ff6): a matrix relaxation can retain the relevant extremal signal without representing the original object exactly. Here the missing bits are the nonlinear product constraints.
- [Transfer-matrix sums](https://github.com/eliottcassidy2000/math/commit/fd01c3171ad897789574ea665c75bd36de5ed4f1): use the exact sum on the transformed object, not a superficially similar adjacency quantity. Here normalization is 2R in adjacent-mass space, not the unknown total slack of fiber products.

## Exact integer replay (JavaScript)

```js
let grids=0,extremizers=0;
function scan(m,n){
 const x=Array(m).fill(0);
 function go(i,r){
  if(i<m-1){for(let j=0;j<=r;j++){x[i]=j;go(i+1,r-j);}return;}
  x[i]=r;
  let q=0,h=Infinity;
  for(let j=0;j<m;j++){const v=x[j]*x[(j+1)%m];q+=v;h=Math.min(h,v);}
  let s=Math.floor(Math.sqrt(h)),R=n-m*s;
  if((q-m*s*s-2*s*R)*(4*m-9)>(m-2)*R*R)throw Error([m,x,s]);
  grids++;
 }
 go(0,n);
}
for(let m of [5,7,9])for(let n=2;n<=12;n++)scan(m,n);
for(let m=5;m<=501;m+=2){
 const a=Array(m).fill(0);a[0]=a[2]=m-2;a[1]=2*m-5;
 const z=a.map((_,i)=>a.reduce((s,_,j)=>s+(j%2?-1:1)*a[(i+j)%m],0));
 const q=z.reduce((s,x,i)=>s+x*z[(i+1)%m],0);
 if(q!==(m-2)*(4*m-9))throw Error(m);
 extremizers++;
}
return {grids,extremizers};
```
