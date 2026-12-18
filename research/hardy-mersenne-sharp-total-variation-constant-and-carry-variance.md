# The sharp repunit TV constant is the carry-variance fluctuation

Let q=2^L−1 and F_L be the density, relative to uniform on that wheel, of two binary blocks of length L with total weight exactly L. Use uniform residue labels, and write
```
A_L(t)=Σ_(h≥1) 2^(−h) D_h(t),
```
where D_h counts cyclic bit disagreements at lag h. This is exactly the leading term in [Littlewood's conditional carry variance](https://github.com/eliottcassidy2000/math/blob/3189d1881e4f246465a69d2bbb92b1971365ec31/research/littlewood-repunit-carry-variance-cyclic-disagreement-spectrum.md).

**Result.** The central residue error is the negative of the normalized carry-variance fluctuation to first order:
```
‖ F_L−1 + (A_L−L/2)/L ‖_2 = O(1/L).
```
Consequently √L(F_L−1) converges in distribution under uniform residue sampling to a normal law of variance 1/12, and
```
sqrt(L) · TV(F_L, uniform) → 1/sqrt(24π).
```
More generally, if W=L+a_L√L with a_L→a bounded, the leading TV constant is |1−2a²|/sqrt(24π). This extends the [mixed rank-one law](https://github.com/eliottcassidy2000/math/blob/374aafe342ef8e836c6cc3a15e36ff887caa5976/research/hardy-mersenne-two-block-gaussian-window-mixed-rank-one.md): its common error direction is an explicit statistic of the marked residue, not just a vector of unknown density deviations.

## The carry statistic under uniform residue sampling

First sample L independent fair bits, writing ξ_i=±1. Omitting the all-ones string gives the uniform canonical residues and costs O(2^−L) in probability. The mean of A_L is L/2+O(L²2^−L). Indeed, replacing the canonical sampling by iid bits changes that mean by O(L2^−L), and under iid bits each nonzero lag modulo L disagrees at half the sites in expectation. Center D_h to obtain −(1/2)Σ_i ξ_i ξ_(i+h). Distinct unordered pairs are orthogonal in L². In particular the variance is L/12+O(L²2^−L): for h and L−h the pair coefficients combine, and the sum of the limiting squared lag weights is Σ_(h≥1) 4^(−h)=1/3, multiplied by L/4.

For a fixed lag cutoff R, the corresponding centered sum satisfies a finite-range central limit theorem. To see this directly, cut the circle and leave gaps of R sites between blocks of length floor(L^(1/3)). The retained block sums are independent, uniformly bounded by O(L^(1/3)); the gap sum has variance o(L) by fixed-range dependence, and block variance divided by L tends to (1/4)Σ_(h≤R)4^(−h). Lindeberg's condition follows from the bound on the independent blocks. The normalized centered tail h>R has L² norm O(2^−R), uniformly in L: each centered D_h has variance at most L/2 by pair orthogonality (including the possible antipodal lag), so use the triangle inequality with the geometric weights. Letting R grow proves the limiting normal law for (A_L−L/2)/√L.

## One mixed moment saturates the collision bound

Let G_L(t) be q/4^L times the sum of (W'−L)² over *all* two-block pairs of residue t, without conditioning on W'. At nonzero t there are q+2 such pairs; at zero there are q+3. The [exact conditional variance and mean](https://github.com/eliottcassidy2000/math/blob/3189d1881e4f246465a69d2bbb92b1971365ec31/research/littlewood-repunit-carry-variance-cyclic-disagreement-spectrum.md) therefore give G_L(t)=A_L(t)+O(L²2^−L) off zero. At zero both statistics are O(L²), and F_L(t)=O(√L) uniformly by the unrestricted pair count. Thus replacing one by the other in the mixed moment below costs exponentially little.

To compute E_uniform(F_L G_L), differentiate e^(−Lv) tr M(x,e^v)^L twice at v=0, extract [x^L], and multiply by q/(4^L binom(2L,L)). This uses the [mixed three-state transfer](https://github.com/eliottcassidy2000/math/blob/d3db70c60904a2ccc24fb3f164358ad67b34bd77/research/hardy-mersenne-two-balanced-blocks-total-variation.md). Its two extra constant carry cycles force the first word to be all zero or all one, so they vanish after the center x^L extraction, even when the second weight is not fixed.

Write K(u,v)=log λ(e^u,e^v) for the log of the continued Perron eigenvalue. The [mixed expansion](https://github.com/eliottcassidy2000/math/blob/374aafe342ef8e836c6cc3a15e36ff887caa5976/research/hardy-mersenne-two-block-gaussian-window-mixed-rank-one.md) gives
```
K_v(u,0)−1=O(u^5),    K_vv(u,0)=1/2+u²/24+O(u⁴).
```
Thus the differentiated top eigenvalue term at v=0 is
```
λ(x,1)^L [L/2 + Lu²/24 + O(L|u|⁴ + L²|u|^10)].
```
The exact marginal λ(x,1)=2(1+x)² gives central coefficient 2^L binom(2L,L); under that saddle the mean of u² for u=iθ is −2/L+O(L⁻²). The remaining terms contribute O(1/L) after normalizing. Terms away from the saddle and from the other eigenvalues are negligible also after differentiating: on a fixed compact region away from x=1 use the strict spectral gap at v=0 and Cauchy's formula on a sufficiently small v-circle, and in the saddle neighborhood use the separated analytic eigenvalues. Hence
```
E_uniform(F_L A_L)=L/2−1/12+O(1/L).
```
Since F_L has mean 1, this is covariance −1/12+O(1/L). Combine it with the [sharp collision coefficient](https://github.com/eliottcassidy2000/math/blob/2b722d70d9a3d43d6111c8c88ac4360243a477ac/research/riemann-mersenne-balanced-two-block-sharp-collision-constant.md), E(F_L−1)²=1/(12L)+O(L⁻²), and with the variance of A_L above. Squaring √L(F_L−1)+(A_L−L/2)/√L gives expectation O(1/L): its three leading terms are 1/12, 1/12, and −1/6. This proves the asserted L² projection and identifies the fluctuation.

Bounded second moments give uniform integrability for the absolute value, so half the mean absolute value converges to half the first absolute moment of the stated normal law. The bounded-window assertion follows from the mixed rank-one law and the triangle inequality. A fixed suffix only permutes the residue labels; the same description applies after undoing that permutation.

## Check and scope

The exact mixed moment can be accumulated by keeping the first weight and the zeroth, first and second centered moments of the second weight in each carry state. For L=32,64,128,256 the exact values of E(F_L G_L)−L/2, displayed approximately, are −0.1075154, −0.0948887, −0.0889864, −0.0861297, tending to −1/12. Direct pair enumeration for 2≤L≤10 separately checked the conditional variance input. This is an integer-residue result, not a statement about actual consecutive primes.

~~~js
function mixedMoment(L){
 const E=Array.from({length:3},()=>[]),weights=[1n,2n,1n];
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let a=0;a<3;a++)for(let b=0;b<3;b++)
  if(a-b===2*j-i-1)E[i].push([j,a,BigInt(b-1),weights[a]*weights[b]]);
 let total=0n;
 const box=()=>Array.from({length:3},()=>Array.from({length:3},()=>Array(L+1).fill(0n)));
 for(let s=0;s<3;s++){
   let P=box();P[s][0][0]=1n;
   for(let i=0;i<L;i++){
     const R=box();
     for(let u=0;u<3;u++)for(let h=Math.max(0,L-2*(L-i));h<=Math.min(2*i,L);h++){
       const A=P[u][0][h],B=P[u][1][h],C=P[u][2][h];if(!A)continue;
       for(const [v,a,b,w] of E[u])if(h+a<=L){
         R[v][0][h+a]+=w*A; R[v][1][h+a]+=w*(B+b*A);
         R[v][2][h+a]+=w*(C+2n*b*B+b*b*A);
       }
     }P=R;
   }
   total+=P[s][2][L];
 }
 let choose=1n;for(let i=1;i<=L;i++)choose=choose*BigInt(2*L+1-i)/BigInt(i);
 const Q=1n<<BigInt(L),den=choose*Q*Q;
 const num=2n*(Q-1n)*total-BigInt(L)*den;
 return [num,2n*den];
}
for(const L of [32,64,128,256]){
 const [n,d]=mixedMoment(L);
 console.log(L,Number(n*10n**15n/d)/1e15);
}
~~~
