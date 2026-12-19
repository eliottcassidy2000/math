# One shifted grid reconstructs a bounded signed pair law

This extends [the shared-grid/Fourier pair decoder](https://github.com/eliottcassidy2000/math/blob/38e868d11e1b05cb81441f123beaf2288d99f732/research/absolute-shtuka-pair-filtration-shared-grid-exact-difference-reconstruction.md). No change is made to the source pair-measure interface. The new ingredient is to put the reference shift at a known edge of the support, making the unsigned readout already injective on signed values.

Let Z=X−Y have finite measure of known mass m and known upper bound b. Use the single shift b and write W=b−Z≥0. Suppose W≤B with B>0. For rounded squared-difference energy E(k) at width k and uniform shared phase, set Y(k)=E(k)/k. Put G(t)=∫(W−t)_+. Then exactly
```
Y(k)=G(0)+2 Σ[j≥1] G(jk),       Y(B)=G(0).
```
Indeed for w between ak and (a+1)k the two possible rounded absolute differences are ak and (a+1)k. The expected square, divided by k, is w+2Σ[j≥1](w−jk)_+: both expressions start at zero, are continuous, and have slope 2a+1 on that interval. The sums vanish above B, so for each t>0 the inverse is finite:
```
G(t) = (1/2) Σ[1≤j≤B/t] μ(j)(Y(jt)−Y(B)).
```
Use the elementary divisor identity to check the inversion. The negative right derivative of G is the strict upper tail of W; mass gives the remaining atom at zero. No small denominator from a sine division occurs. If every normalized read has absolute error at most ε, the reconstructed stop-loss value at t>0 has error at most floor(B/t) ε. This bound is for G, not an assertion of uniform pointwise recovery of a continuous density.

## Optimal finite bank for any known alphabet

Translate the largest signed value to 0, giving a known alphabet 0=d₀<d₁<...<d_D=B for W. Exactly D scalar energy reads are necessary and sufficient, even among adaptive schemes allowed to select arbitrary shifts and widths.

Read Y(B) for the mean. For each i=2,...,D choose one width k_i strictly between d_(i−1) and d_i. After subtracting the mean, the remaining kernel is zero on every d_j with j<i and strictly positive at d_i. Descend from i=D to i=2 to solve those masses. The mean determines the mass at d₁; known total mass gives the mass at d₀. The lower bound runs any proposed deterministic exact scheme on an interior probability vector. With fewer than D scalar reads, the realized linear functionals together with mass have a nonzero common kernel. A small perturbation along it is still a probability law and produces the identical read transcript (and hence identical choices). This lower bound concerns unrestricted real probability weights.

For the consecutive alphabet {0,1,...,D}, integer widths 1,...,D themselves give the optimum by the finite inversion. For (1≤j≤D), recover mass at j as G(j−1)−2G(j)+G(j+1), taking G zero at and above D. In particular a signed alphabet {−M,...,M} needs exactly 2M widths at the one shift b=M. The mass at zero in the shifted alphabet comes from total mass, not a further width.

This reconstructs the signed *difference law on each edge*. It neither produces a joint distribution nor glues the corresponding integral charts. Common translations of the original marked filtrations remain invisible.

### Exact integer replay for consecutive alphabets

```js
// Exact scaled rows at integer test widths for masses, not normalized probabilities.
function check(D,p) {
 const B=BigInt(D), y=Array(D+1).fill(0n);
 let M=0n;for(let j=0;j<=D;j++)M+=BigInt(j)*p[j];
 for(let k=1;k<=D;k++)for(let j=0;j<=D;j++){
   let a=BigInt(Math.floor(j/k)),r=BigInt(j%k),K=BigInt(k);
   y[k]+=p[j]*(K*a*a+r*(2n*a+1n)); // E(k)/k
 }
 const G=Array(D+2).fill(0n);
 for(let k=D-1;k>=1;k--){G[k]=(y[k]-y[D])/2n;
   for(let j=2*k;j<D;j+=k)G[k]-=G[j];
 }
 G[0]=y[D];
 for(let j=1;j<=D;j++)if(G[j-1]-2n*G[j]+G[j+1]!==p[j])throw Error('inverse');
 if(y[D]!==M||B<=0n)throw Error('baseline');
}
for(let D=1;D<=30;D++)check(D,Array.from({length:D+1},(_,i)=>BigInt(i*i+2*i+1)));

```
