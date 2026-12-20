# The raw cyclic mixed-triangle bank amplifies real noise quadratically

[Weil's seam calculation](https://github.com/eliottcassidy2000/math/blob/bed157ef3b97409a6dca462780d4b9e60e3dc6d5/research/weil-bsd-cyclic-reflection-seam-exact-spectrum-stability.md) gives order n amplification for real edge differences on one reflection seam. For [Erdős's direct cyclic square bank](https://github.com/eliottcassidy2000/math/blob/5a7e11dbee452dad38c4b18c3cfecb81ea8d92b9/research/erdos-bsd-mixed-bank-direct-cyclic-square.md), the inverse on **all raw real triangle reads**, in Euclidean norms, has order n² for each fixed d≥3 as n→∞. The unknown is the real oriented edge cochain modulo vertex gradients; the quotient norm is minimum Euclidean edge norm. This is independent of the binary adversarial guarantee and of arithmetic height.

Let X(i,j) be the cross-edge oriented from root i to leaf j, U(i,j) the edge from root i to root j, and V(i,j) from leaf i to leaf j. Read, for i<j, h=0,...,d−1, ℓ=i+j+h mod n,
```
R_h(i,j) = U(i,j) + X(j,ℓ) − X(i,ℓ),
L_h(i,j) = V(i,j) + X(ℓ,i) − X(ℓ,j).
```
Use a real vertex-gradient gauge to center each row and column of X, possible by subtracting the row and column means with the grand mean restored. The norm of centered X is a lower bound for the quotient norm, since every additive row-plus-column change is orthogonal to it.

## Upper bound on amplification

Let E be the sum of squares of all raw reads. Take only R_(h+1)−R_h for h=0,1. At fixed ℓ=i+j+h the difference is Y_ℓ(j)−Y_ℓ(i), with Y_ℓ(i)=X(i,ℓ+1)−X(i,ℓ). The two center conditions are i+j≡ℓ and i+j≡ℓ−1. The resulting union of two reflection matchings (loops removed) is connected, since applying both reflections generates translation by one. So the graph is a spanning path (degree at most two and at least one fixed point among the two reflection maps). Each undirected nonloop comparison appears exactly once for the given ℓ. Summed over ℓ the difference squares are at most 4E, by (a−b)²≤2a²+2b².

Each Y_ℓ has mean zero over its path, so the elementary path Poincaré estimate gives sum of its vertex squares ≤n² times its edge-gradient squares. Apply a second Poincaré estimate to each mean-zero row of X on the cycle, now in ℓ, giving ||X||²≤4n⁴E. The estimates follow, for example, by writing the variance as an average of squared differences and applying Cauchy–Schwarz along paths of length <n. Use the h=0 equations to recover U,V in the same gauge. For each shore and h=0 a given cross entry appears in at most one unordered-pair equation (the other within-shore index is determined by ℓ). Thus ||U||²+||V||² is at most a constant times E+||X||². This supplies a representative with norm O(n²√E). It also proves that only vertex gradients are in the real kernel. This direction uses just the first three bands.

## Matching example: an orbit that cancels both first derivatives

On the unit two-torus let
```
F(x,y) = Σ w cos(2π(ax+by)),
(a,b,w) = (1,2,3), (−1,3,2), (2,−3,−1),
          (−2,−1,−3), (−3,1,−2), (3,−2,1).
```
The six frequencies are closed under the two substitutions (a,b)→(−a,a+b) and (a,b)→(a+b,−b). For the former, b times the old weight equals (a+b) times the new weight; for the latter the analogous statement holds for a. Checking the six rows proves
```
F_y(x,y)=F_y(y−x,y),      F_x(x,y)=F_x(x,x−y).
```
Take X(i,j)=F(i/n,j/n). Choose U,V to cancel the h=0 reads. In R_h, expand the shifted second coordinate from ℓ₀/n=(i+j)/n. The first derivatives at the two row indices agree since they reflect about ℓ₀; the linear term cancels. In L_h the first-coordinate derivatives agree for the same reason. Every raw read is O(h²/n²), by bounded second derivatives, uniformly in n. There are O_d(n²) reads, so the observation norm is O_d(1/n). For n≥7 both row and column means are zero and the distinct modes up to sign give ||X|| comparable to n by trigonometric orthogonality (or simply convergence of Riemann sums). The quotient norm is therefore Ω(n), proving the Ω_d(n²) inverse bound. The one-seam mode alone does not give this jointly near-invisible direction.

The [temporal Pascal antiderivative](https://github.com/eliottcassidy2000/math/blob/23be2e19bade5399a0aaef37378010524bacd598/research/gilbreath_exact_temporal_pascal_twist_decoder_20261214.md) suggested pricing the intermediate difference before inverting it. The [marked Pell split](https://github.com/eliottcassidy2000/math/blob/a7066bdefaebf8a59e923658c583d97caaaa45f2/05-knowledge/results/sqrt2_splitting_recursion_integral_cyclotomic_defect_20261209.md) suggests testing the entire orbit, not only the scalar split; here the six coupled frequencies are essential. The [Clebsch cut-side archive](https://github.com/eliottcassidy2000/math/blob/a7066bdefaebf8a59e923658c583d97caaaa45f2/07-reflections/the-cut-side-is-classical-clebsch-and-the-permutohedron.md) keeps the gauge and cycle quotient separate. This result controls perturbations of real triangle sums; it neither transfers to an integer prime-gap estimate nor supplies a BSD height bound. The current companion on continuous Legendre guards cancels low-order frequency directions in a different window optimization; no equality of those costs is claimed.

Replay checks the exact integer Fourier coefficient identities, then numerically prints the witness amplification divided by n² for d=3. This quantity lower-bounds the full amplification divided by n².
```js
const modes=[[1,2,3],[-1,3,2],[2,-3,-1],[-2,-1,-3],[-3,1,-2],[3,-2,1]];
const W=new Map(modes.map(([a,b,c])=>[a+","+b,c]));
for(const [a,b,w] of modes){
 if((a+b)*W.get([-a,a+b].join())!==b*w||
 (a+b)*W.get([a+b,-b].join())!==a*w)throw Error("reflection");
}
let ratios=[];
for(const n of [16,32,64,128,256]){
 const X=(i,j)=>modes.reduce((s,[a,b,w])=>s+w*Math.cos(2*Math.PI*(a*i+b*j)/n),0);
 let E=0,Q=0;for(let i=0;i<n;i++)for(let j=0;j<n;j++)Q+=X(i,j)**2;
 function R(i,j,k){return X(j,k)-X(i,k);}
 function L(i,j,k){return X(k,i)-X(k,j);}
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let h=0;h<3;h++)
  E+=(R(i,j,i+j+h)-R(i,j,i+j))**2+(L(i,j,i+j+h)-L(i,j,i+j))**2;
 ratios.push([n, Math.sqrt(Q/E)/(n*n)]);
}
console.log(ratios);
```
