# The gap-one Rule 30 parity tail is sharp at every positive error radius

[Euclid's Fibonacci bound](https://github.com/eliottcassidy2000/math/commit/0fd722ae596a0b6a9dde1d3a3523b76e7e4f0889) gives the uniform fixed-pair exponent I(delta) for either lower tail on an odd gap, and proves sharpness at zero agreement for gap one. In fact the *entire* rate is sharp on 0<delta<1/4, with an exact lattice prefactor.

Use a fair suffix, taking m consecutive gap-one spokes after the fixed head. The number A_m of agreements counts adjacent 00 pairs in an (m+1)-bit fair word, allowing overlaps. Let
```
rho(z) = (1+z+sqrt((1-z)^2+4))/4,
D(z) = z rho'(z)/rho(z),
sigma²(z) = z D'(z).
```
Take 0<delta<1/4 fixed, and let z∈(0,1) solve D(z)=delta. For integers k=delta*m+O(1), as m→infinity,
```
Pr(A_m ≤ k) ~ A(z) rho(z)^m z^(−k) / [(1−z) sqrt(2 pi m sigma²(z))],
A(z) = (2 rho(z))² / [2(1+(2 rho(z)−1)²)].
```
The factor z^(−k) retains the actual integer cutoff. In particular at delta=0.1 the exact exponent is 0.0469446723..., and the upper bound for an individual phase pair cannot be improved uniformly, even for positive error allowance. Improving the all-pairs window beyond its union-bound exponent would need information that distinguishes the pairs or their dependence.

## Exact run count

A word of length n=m+1 with r positive zero runs and k adjacent 00 pairs has exactly k+r zeros. Their compositions into r runs contribute binom(k+r−1,r−1), and placing the runs in the slots around the n−k−r ones contributes binom(n−k−r+1,r). Sum their product over r≥1, adding 1 for k=0 for the all-one word. This gives the exact numerator for the point law, with denominator 2^(m+1). At k=0 it is the Fibonacci count.

## Prefactor by a two-state contour

Write M(w)=1/2 times [[w,1],[1,1]]. The generating polynomial is G_m(w)=(1/2) 1ᵀ M(w)^m 1, tracking the last bit and charging w only to a 00 transition. At a positive real z, the Perron eigenvalue is rho(z), the other eigenvalue has strictly smaller modulus, and an eigenvector is (2rho(z)−1,1). The Perron projection gives precisely the displayed A(z). The variance is positive: writing lambda=2rho, one has sigma²=D−D²+z²lambda''/lambda and lambda''=2/((1−z)²+4)^(3/2). Thus D increases continuously from 0 to 1/4 as z rises from 0 to 1.

Extract [w^k] G_m(w)/(1−w) on the circle |w|=z. Off the positive real point its tilted matrix has spectral radius strictly below rho(z). To see this, if the modulus bound were attained, equality in the row triangle inequalities, together with the strictly positive matrix M(z), would force all entry phases to be a common phase times differences of vertex phases. The 11 loop has phase 0, forcing the common phase to be 0; the 00 loop then forces arg(w)=0. The gap is uniform away from angle 0 by compactness. Near angle 0 the Perron branch is analytic, and its log expansion is log rho(z)+i delta theta−sigma² theta²/2+O(theta³). On |theta|≤m^(−2/5) the O(1) cutoff offset times theta tends to zero and the normalized integral is Gaussian. Between there and a fixed small angle the negative quadratic gives an exponentially small remainder, and the other eigenvalue is negligible locally. The analytic amplitude at theta=0 is A(z)/(1−z). This proves the formula with the lattice tail factor. Boundary delta=0 still uses the exact Fibonacci count; the saddle statement is for fixed interior delta.

This is a sharp marked *agreement* obstruction, not a minimum-distance bound for even gaps, full phase recovery or the single-seed tape.

## Archive draws

* [Parity-chain Pollock partition function](https://github.com/eliottcassidy2000/math/commit/8858eec35d08492525e91f2efc83599b5578a12a): charge a pair interaction to one marked edge of a small transfer matrix.
* [Primitive Collatz run enumeration](https://github.com/eliottcassidy2000/math/commit/3c9243b7c65e5670ed06acf7648c92757b8d557a): count compositions and placements separately before taking a growth limit.
* [Count-resolved arithmetic saddle](https://github.com/eliottcassidy2000/math/commit/dfd2eaa3af394cebf4d535de1a0bb80f0a5bf3a6): keep the exact integer cutoff in the coefficient extraction. These are technique comparisons only.

## Replay

780 exact point counts against the run formula, 65,534 binary words, and nine finite-size saddle diagnostics against exact integer tails. The diagnostics are not used in the saddle proof.

```js
function choose(n,k){if(k<0||k>n)return 0n;k=Math.min(k,n-k);let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-k+i)/BigInt(i);return a;}
function runCount(n,k){let a=k===0?1n:0n;for(let r=1;r<=n-k;r++)a+=choose(k+r-1,r-1)*choose(n-k-r+1,r);return a;}
function counts(m,K=m){let a=Array(K+1).fill(0n),b=a.slice();a[0]=b[0]=1n;
 for(let t=0;t<m;t++){const na=[],nb=[];for(let j=0;j<=K;j++){na[j]=b[j]+(j?a[j-1]:0n);nb[j]=a[j]+b[j];}a=na;b=nb;}return a.map((x,j)=>x+b[j]);}
function info(z){const D=Math.sqrt((1-z)**2+4),L=(1+z+D)/2,l1=(1+(z-1)/D)/2,r=L-1,d=z*l1/L;
 return {d,L,rho:L/2,A:L*L/(2*(1+r*r)),variance:d-d*d+z*z*2/(L*D**3)};}
function saddle(d){let lo=0,hi=1;for(let j=0;j<64;j++){const z=(lo+hi)/2;if(info(z).d<d)lo=z;else hi=z;}return (lo+hi)/2;}
function logBig(n){const k=n.toString(2).length,s=Math.max(0,k-53);return Math.log(Number(n>>BigInt(s)))+s*Math.log(2);}
let exact=0,brute=0,diag=[];
for(let m=0;m<=38;m++){const a=counts(m);
 for(let k=0;k<=m;k++){if(a[k]!==runCount(m+1,k))throw Error('run table');exact++;}
 if(m<=14){const b=Array(m+1).fill(0n);for(let x=0;x<2**(m+1);x++){
  let k=0;for(let j=0;j<m;j++)if(!((x>>j)&3))k++;b[k]++;brute++;
 }if(String(a)!==String(b))throw Error('brute table');}
}
for(const d of [.04,.1,.2]){
 const z=saddle(d),{rho,A,variance}=info(z);
 for(const m of [200,800,2400]){
  const k=Math.floor(m*d),a=counts(m,k),sum=a.reduce((s,x)=>s+x,0n),logp=logBig(sum)-(m+1)*Math.log(2);
  const lhat=Math.log(A)+m*Math.log(rho)-k*Math.log(z)-Math.log(1-z)-.5*Math.log(2*Math.PI*m*variance);
  const ratio=Math.exp(logp-lhat);
  if(m===2400&&Math.abs(1-ratio)>.05)throw Error([d,m,ratio]);
  diag.push({d,m,z,ratio,rate:d*Math.log(z)-Math.log(rho)});
 }
}
({exact,brute,diag});
```
