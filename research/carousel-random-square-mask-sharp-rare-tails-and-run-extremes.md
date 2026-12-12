# Sharp rare norm tails and conditional run extremes for carousel square masks

**Dec 12, 2026.** Fix 0<ρ<1 and choose h of m adjacent-square deletions uniformly, with ρ_m=h/m→ρ. The Gaussian regime of the [random mask norm](https://github.com/eliottcassidy2000/math/commit/2cbbf784e62fbacdfd13ba0f85397064ef2dba13) has a sharp rare-placement counterpart. An entropy rate and a lattice prefactor describe the far tails; conditioning on a rare norm band gives two independent logarithmic longest-run laws, one for deleted and one for retained squares.

## The norm can resolve each run-count bin

Write Λ for the unnormalized norm and let Λ_f be its uniform fractional-deletion comparator at the same density,
```
Λ_f=2 cot(π/(2m))−4ρ_m sin(π/m).
```
If J counts deleted runs, the uniform transfer-phase expansion in the random mask result gives
```
Z_m = m(Λ−Λ_f)/(2π) = J/m + O(m⁻²).
```
For example, the cubic phase there is m+12h−6J; expanding Λ_f cancels the m+12h terms. Thus for sufficiently large m, the norm bands |Z_m−j/m|<1/(2m) distinguish successive j exactly. In particular comparisons at thresholds between bands incur no spectral error in their probabilities.

## Entropy rate and sharp tails

For x=j/m in a compact subinterval of (0,min(ρ,1−ρ)), put
```
I_ρ(x)=H(ρ)−ρ H(x/ρ)−(1−ρ)H(x/(1−ρ)),
H(y)=−y log y−(1−y) log(1−y).
```
Then the mass of that norm band is
```
Pr(J=j) = (1+O(1/m)) exp(−m I_(ρ_m)(x))
          / sqrt(2πm (ρ_m−x)(1−ρ_m−x)).
```
The parameter in a finite-m exponent is ρ_m, not the limiting ρ. This comes from inserting factorial Stirling formulas into the exact cyclic formula m j/(h(m−h)) · binom(h,j) binom(m−h,j)/binom(m,h). The size-bias factor cancels the x in the Stirling prefactor. Uniform binomial entropy estimates to logarithmic error also show that Z_m has rate I_ρ on the closed interval [0,min(ρ,1−ρ)] (infinite rate outside it), since it differs uniformly from J/m by O(m⁻²).

For a right tail with j/m→x>ρ(1−ρ) in that interior, multiply the band mass by (1−q_x)⁻¹, where
```
q_x=(ρ−x)(1−ρ−x)/x².
```
For a left tail x<ρ(1−ρ), multiply by (1−q_x⁻¹)⁻¹. The equivalences use the exact ratio p_(j+1)/p_j=(h−j)(m−h−j)/(j(j+1)); its monotonicity bounds the rest of the respective tail by a convergent geometric series. These are sharp spectral tails at the intervening half-bin thresholds, not necessarily at a threshold chosen inside a band.

## Rare norms do not usually require a macroscopic run

Condition on a single band with j/m→x in the stated interior, and root the cyclic mask at a uniformly chosen deleted-run start. Marking that start gives independent uniform positive compositions of h and m−h, both into j parts. Each ordered pair of compositions has exactly m choices of root location, and every mask with j runs admits exactly j marked starts. Thus the longest deleted and retained runs are independent under the conditioning (rooting does not change their lengths).

For a uniform positive composition of N into j parts let M_N be its maximum and a_N=1−j/N. For thresholds L_N with j a_N^(L_N)→τ∈(0,∞),
```
Pr(M_N ≤ L_N) → exp(−τ).
```
Indeed for any k specified parts, requiring all to exceed L removes kL from the total and gives ratio binom(N−kL−1,j−1)/binom(N−1,j−1). For fixed k and L=O(log N) this ratio is a_N^(kL)(1+o(1)) by the falling-factorial product. The exceedance count's factorial moments tend to τ^k, or its zero probability follows by upper and lower inclusion-exclusion truncations. This is the lattice longest-run law. Apply it separately to N=h and N=m−h: the respective lengths divided by log m converge in probability to
```
1/[−log(1−x/ρ)]    and    1/[−log(1−x/(1−ρ))].
```
For those concentration statements use the first moment above the proposed scale and the second factorial moment below it; both products remain valid for L=O(log m). Hence an exponentially rare interior spectral placement still has two logarithmic longest runs, with constants that change continuously with the chosen norm band. The conclusion excludes the boundary x=0 where macroscopic runs are possible, and it is not a claim about arbitrary missing graphs.

## Exact replay

Enumerate all short cyclic masks and compare joint (run count, longest deleted, longest retained) counts with the two composition counts:
```js
const C=(n,k)=>{if(k<0||k>n)return 0;let x=1;for(let j=1;j<=k;j++)x=x*(n-j+1)/j;return x;};
function bounded(n,j,L){
 let s=0;for(let k=0;k<=j;k++)s+=(-1)**k*C(j,k)*C(n-k*L-1,j-1);
 return s;
}
let checks=0,shapes=0;
for(let m=2;m<=13;m++){
 const obs=new Map(), js=new Map();
 for(let z=1;z<2**m-1;z++){
  const a=Array.from({length:m},(_,j)=>z>>j&1),h=a.reduce((s,x)=>s+x,0);
  const q=a.findIndex((x,i)=>x!==a[(i+m-1)%m]);
  let j=0,u=0,v=0,l=0;
  for(let t=0;t<m;t++){
   const i=(q+t)%m;l++;
   if(a[i]!==a[(i+1)%m]){if(a[i]){u=Math.max(u,l);j++;}else v=Math.max(v,l);l=0;}
  }
  const k=[h,j,u,v].join(), key=[h,j].join();
  obs.set(k,(obs.get(k)||0)+1);js.set(key,(js.get(key)||0)+1);
 }
 for(const [key,total] of js){
  const [h,j]=key.split(',').map(Number),r=m-h;
  if(total*j!==m*C(h-1,j-1)*C(r-1,j-1))throw Error('run count');
  for(let L=1;L<=h;L++)for(let M=1;M<=r;M++){
   let k=[h,j,L,M].join(),a=bounded(h,j,L)-bounded(h,j,L-1),b=bounded(r,j,M)-bounded(r,j,M-1);
   if((obs.get(k)||0)*j!==m*a*b)throw Error([m,k]);checks++;
  }
  shapes++;
 }
}
console.log({checks,shapes});
```
