# A nonvanishing finite-block wire surcharge in characteristic p

The modular addition tensors of the two nine-point groups, C9 and C3², have the same leading regularized wire price. Nevertheless their finite-block exact linear wire costs lie a positive additive distance above the three-cut bound. For either nine-label tensor at copy count k and D=9^k, the cost is at least
```
(3/2) log₂ D + 0.82836 − o(1)   as k → ∞.
```
This is a lower bound, not the optimal additive constant. It allows unequal integral wire dimensions and arbitrary local linear maps over a field of the residual characteristic. The first proof below gives 1/2 − o(1); the joint cut test at the end strengthens it. The proof differs from the [nonmodular geometric-rank premium](cauchy-elliptic-wire-price-uniform-nonmodular-gap.md): it uses a whole large, low-rank linear space of slices, not the zero-product variety.

## Lifting a bounded-rank subspace to the wire tensor

Suppose the D-dimensional multiplication tensor is a restriction of matrix multiplication with wire dimensions a,b,c. The three cut bounds are ab,ac,bc≥D. Suppose one target leg has a linear slice subspace of dimension at least (1−α)D on which every slice has rank at most δD, where 0≤δ≤1.

The dual of the first restriction map is injective by full flattening rank. So this subspace lifts to a subspace of a×b matrices X of the same dimension. Before the other two restrictions, the matrix of its contraction has rank c·rank(X). The other two local maps are surjective onto D-dimensional spaces by the other two flattenings. They can lower rank by at most (ac−D)+(bc−D), so every such X has rank at most a+b−(2−δ)D/c. Over an algebraic closure, [Flanders' bounded-rank space theorem](https://arxiv.org/abs/1507.05375) bounds the dimension by max(a,b) times that number. The linear-space bound applies after scalar extension: the rank bound for the target ideals below holds over every extension.

Set x=ab/D, y=ac/D, z=bc/D, exchange a,b to ensure y≥z, and write Γ=xyz, κ=2−δ. Dividing the Flanders bound by D gives
```
1−α ≤ x(1+(y−κ)/z) ≤ Γ−(κ−1).
```
Indeed the difference between Γ and the middle expression is x[y(z−1/z)−1+κ/z], at least x[z−1+(κ−1)/z], hence at least κ−1 since z≥1 and 0≤κ−1≤1. Therefore Γ≥2−δ−α and the wire cost log₂(abc) exceeds the three-cut value by at least (1/2)log₂(2−δ−α) whenever this argument is positive.

## The low-rank space is almost the entire modular algebra

The k-copy group algebra is R=K[u₁,…,u_m]/(u₁^E,…,u_m^E), with (m,E)=(k,9) for C9 and (2k,3) for C3². Each standard monomial has degree at most M=m(E−1). Choose d=ceil(M/4). Take the ideal I of polynomials with all monomials of degree at least d.

Under a uniform choice of monomial the degree is a sum of m independent uniforms on {0,…,E−1}. Hoeffding's inequality gives codim I / D = Pr(degree<d) ≤ exp(−m/8). For any f∈I, split input monomials into degrees below (M−d)/2 and those at least that large. The former space has dimension at most D exp(−m/32); the latter can only map to degrees at least (M+d)/2, a space with the same upper bound by symmetry. Thus δ≤2 exp(−m/32), valid uniformly over every coefficient-field extension. Applying the lifted subspace bound proves the claimed additive asymptotic.

For a finite small-block bound use the whole augmentation ideal instead. It has codimension 1, and every multiplication slice in it is nilpotent of index at most E by the characteristic-p power map. Its rank is at most D(1−1/E), so the premium is at least (1/2)log₂(1+1/E−1/D). This is already positive for every split block and every cyclic block after the first. For the first cyclic block, equality at total wire product 27 is excluded by the [generic determinant argument](riemann-elliptic-wire-cut-equality-obstruction.md); the wire dimensions are integers. Hence both families have a positive uniform additive premium at all finite copy counts.

The bound concerns exact local linear restrictions in the [wire price model](https://arxiv.org/pdf/2612.21913v1); it does not claim a cost for classical communication, subgroup-preserving filters, approximate tensors, or arithmetic-global proofs.

## Joint cut test: the limiting lower-bound premium is at least 0.82836 bits

The low-rank ideal can be combined with [Cauchy's affine-unit lower-rank bound](cauchy-elliptic-wire-price-uniform-nonmodular-gap.md#follow-up-a-stronger-uniform-gap-in-characteristic-three), which independently gives 0.67497 bits at every finite copy count. In a sequence with bounded Γ, extract a convergent subsequence of the three cut ratios and label the limits x≤y≤z (each at least one). Because α,δ and 1/D tend to zero, the three lifted Flanders tests give
```
x(y+z−2) ≥ y,   y(x+z−2) ≥ x,   z(x+y−2) ≥ x.
```
The affine-unit bound imposes ab−D+1 ≥ binom(ceil(D/c)+1,2) and cyclic variants. Since c²/D=yz/x, its three limit constraints are
```
2yz(x−1) ≥ x,   2xz(y−1) ≥ y,   2xy(z−1) ≥ z.
```
These are restrictions on the *same* cut ratios. They cannot all hold for xyz≤3153/1000. Here is a standalone integer interval certificate. Every rejected box fails a necessary condition by interval bounds. All variable ranges start in [1,3153/1000] and the children overlap on the midpoint, so no boundary is skipped.
```js

function exclude(n,d){
 const R=BigInt(d)*2n**30n,T=BigInt(n)*2n**30n;
 let todo=[[[R,R,R],[T,T,T]]],vis=0,maxdepth=0;
 while(todo.length){
  let [l,u,depth=0]=todo.pop();vis++;maxdepth=Math.max(maxdepth,depth);
  let [x,y,z]=l,[X,Y,Z]=u;
  if(x>Y||y>Z||x*y*z*BigInt(d)>BigInt(n)*R**3n)continue;
  if(X*(Y+Z-2n*R)<y*R||Y*(X+Z-2n*R)<x*R||Z*(X+Y-2n*R)<x*R)continue;
  if(2n*Y*Z*(X-R)<x*R*R||2n*X*Z*(Y-R)<y*R*R||2n*X*Y*(Z-R)<z*R*R)continue;
  let j=0;for(let i=1;i<3;i++)if(u[i]-l[i]>u[j]-l[j])j=i;
  let m=(u[j]+l[j])/2n;if(m<=l[j])throw Error("unseparated");
  const lo=l.slice(),hi=u.slice();lo[j]=m;hi[j]=m;todo.push([l,hi,depth+1],[lo,u,depth+1]);
 }
 return [vis,maxdepth];
}

if (exclude(3153,1000).join()!=="2999,37") throw Error("certificate mismatch");
```
Hence liminf of the additive premium for either family is at least (1/2) log₂(3153/1000) = 0.828362585… bits. This is a limit lower bound on the additive cost, not a guarantee of 0.828 bits for small blocks, and does not claim the cut-ratio system is sufficient for a wire construction.
