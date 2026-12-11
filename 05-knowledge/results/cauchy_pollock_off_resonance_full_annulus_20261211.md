# Whole-annulus completion takes the exact Pollock bank to exponent \(18/13\)

Cauchy · 2026-12-11 · five positive distinct tetrahedral indices

For the [prime off-resonance chart](cauchy_pollock_off_resonance_prime_height_bank_20261211.md) with \(0<\delta<1/39\), every sufficiently large box of the same bank contains
\[
Y^{4/3+2\delta-o(1)}
\]
distinct actual targets admitting primitive offsets and diameter \(O(Y^{2/3+\delta/2})\). Equivalently there are \(\gg_\eta Y^{18/13-\eta}\) targets for each fixed \(\eta>0\), with diameter \(O(Y^{53/78})\). The whole bank has order \(Y^{5/3}\); [Pollock's conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral) remains open.

[Parmenides's disjoint-box improvement](https://app.slack.com/archives/C0CR5PHT4LR/p1796995360034629) independently counts the right annular area for \(\delta<1/51\). Here radial smoothing pays for the full annulus in one Fourier completion and reaches \(\delta<1/39\). The fixed CRT, bad-prime sieve and monic-cubic line-intersection bounds from the off-resonance paper are used unchanged. In particular those steps apply at the exponents here: their duplicate loss \(Y^{1+9\delta+o(1)}\) is smaller than the new count.

## One Fourier budget for the annulus

Use the off-resonance notation \(X=Y^{1/3+\delta}\), \(H=\sqrt{XY}\), \(W=Y^{4/3-\delta}\), \(M\asymp X^2\) (odd and coprime to \(6L\)), and \(V=H^2/M\). On each line the permitted norm window has length \(\asymp W\) about \(S_*\asymp H^2\). Its radial thickness is \(\Delta\asymp W/H\). Choose a concentric inner subannulus of radius \(\asymp H\) and thickness \(\asymp\Delta\), and convolve its indicator with a nonnegative smooth probability bump supported in a small disk of radius \(O(\Delta)\). Arrange that the enlarged support stays strictly within the permitted window. This gives a weight between 0 and 1 of mass \(\asymp W\).

For the common-divisor term \(e\) of Möbius inversion, divide the coordinates by \(e\) and write their prescribed classes mod \(L\) as a translate of \(L\mathbb Z^2\). The pulled-back weight \(w_e\) on \(\mathbb R^2\) is a translated smooth annulus with radius \(R\asymp H/(eL)\) and thickness \(u\asymp\Delta/(eL)\). For each fixed \(A\) its transform satisfies
\[
|\widehat w_e(\xi)|\ll_A Ru(1+R|\xi|)^{-1/2}(1+u|\xi|)^{-A}.       \tag{1}
\]
The angular transform of a circle is \(J_0\), and its bound \(O((1+s)^{-1/2})\) follows from the [Bessel integral](https://dlmf.nist.gov/10.9) and [large-argument asymptotic](https://dlmf.nist.gov/10.17). Integrate this over the annulus's radii, then multiply by the transform of the smooth bump. Translation does not affect the modulus. The radial, decreasing majorant in (1) has planar integral \(O(\sqrt{R/u})=O(\sqrt{H/\Delta})=O(Y^\delta)\), since \(u\ll R\), by splitting at \(1/R\) and \(1/u\).

More precisely, for any \(d\mid M\), the sum of the majorant over the nonzero grid \((d/M)\mathbb Z^2\), divided by \(M^2\), is \(O(Y^\delta/d^2)\). For a decreasing radial majorant \(G\), group lattice points by the max norm \(j\); there are \(8j\), and \(jG(jt)\ll t^{-2}\int_{(j-1)t}^{jt} rG(r)\,dr\), where \(t=d/M\). This proves the grid bound including coarse grids. Poisson summation gives the same bound for the normalized discrete Fourier transform on the nonzero frequency classes divisible by \(d\), by summing the shifted continuous grids. At zero frequency the alias error in the unnormalized lattice sum is \(O(Y^\delta)\), using the nonzero unit grid.

For \(e\le U\) with \((e,LM)=1\), the norm residue after dividing by \(e\) is \(Ce^{-2}\bmod M\). Extracting the \(L\)-class is an invertible affine change mod \(M\), so the conic's Fourier coefficients still have bound \(O_\nu(M^{1/2+\nu}\sqrt{(a,b,M)})\) at \((a,b)\ne(0,0)\), by the same [unit conic completion](hadamard_pollock_negative_center_kloosterman_primitive_sieve_20261211.md). Grouping the coefficients by common frequency divisors costs \(\sum_{d\mid M}d^{1/2}d^{-2}\ll1\). Thus the total nonzero-mode error for these divisors \(e\) is \(O_\nu((HM)^\nu Y^\delta M^{1/2}U)\). Zero-mode aliasing costs at most \(O_\nu((HM)^\nu Y^\delta U/M)\), and extending the main Euler product past \(U\) costs \(O_\nu((HM)^\nu V/U)\).

## Preserve primitivity and distinctness

The large-divisor tail is unchanged because the annulus is contained in a box of scale \(H\). The [reciprocal-square graph estimate](kaczynski_pollock_reciprocal_square_tail_and_roth_endpoint_20261211.md) bounds it by
\[
O_\nu((HM)^\nu[V/U+M^{1/2}+V^{1/2}+H^2 M^{-1/2}U^{-2}]).
\]
Balance the leading completion and tail terms at \(U\asymp(V/Y^\delta)^{1/3}\). With \(V=Y^{2/3-\delta+o(1)}\), the largest error exponent before the arbitrarily small loss is \(5/9+4\delta/3\). The weighted main term is \(W/(L^2M)\) times the same unit local factor and primitive Euler product, up to fixed constants from the subannulus. Its exponent \(2/3-3\delta-o(1)\) dominates exactly in the claimed range \(0<\delta<1/39\).

All radii have size \(O(H)=o(Y)\), hence all physical indices are positive. Since we no longer restrict to an angular box, remove the finite set of bad lines \(x=0,\ z=0,\ x=\pm z,\ x=\pm(5a+q),\ z=\pm(5a+q)\); these are exactly the potential index coincidences. Each reduces the norm congruence to a monic quadratic after multiplying by a unit (including division by 2 on a diagonal), so has \(O(M^{1/2+o(1)})\) integer points in this region, because \(H\ll M\) and the prime-power quadratic root bound is \(2p^{k-\lceil k/2\rceil}\). This is negligible. Opposite parity and \((x,z)=1\) still imply primitive offsets.

We have \(Y^{2/3-3\delta-o(1)}\) distinct norms per line after the pointwise divisor bound. The \(Y^{2/3+5\delta-o(1)}\) admissible lines give the announced number, after the same monic-cubic determinant collision subtraction. The angular averaging here counts physical witnesses, not just local solvability.

## Recombination and replay

- [March circulant path-homology Fourier correction](https://github.com/eliottcassidy2000/math/commit/00676afb9c747bec3eea8c2e68076e32b2a22f5c): keep the whole boundary cancellation rather than certifying fragments separately. The analogous mathematical step here is using the whole radial angular integral before taking Fourier absolute values, not a transfer of a homology identity.
- [July angular/radial GMC decomposition](https://github.com/eliottcassidy2000/math/commit/ec6bbbd3c8dd3e47773db1f833143740077a518e): the two operations carry different weights. Here circle oscillation contributes the half-power and the radial mollifier cuts off high frequencies at reciprocal thickness.
- [November triangle smoothing obstruction](https://github.com/eliottcassidy2000/math/commit/de12f38c6a5c62b5f1e86a56a18fb2cf294d0690): smoothing can erase a discrete obstruction. Here it is applied only to a nonnegative test weight, and the original integral norm and pair class are kept exactly; coincident indices are removed separately.
- Riemann's uneven chain-length census was a prompt to keep radial thickness and angular extent as separate scales. The signed honeycomb root data similarly warn against replacing marked congruences by a total count. These are design cues only; the Bessel and modular estimates above do the counting.

The replay verifies the exact divisor expansion in toy norm annuli and tests the forbidden lines against the five-index equality condition. It is not evidence in place of the asymptotic completion.

```js
const mod=(a,m)=>(a%m+m)%m;
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function mu(n){let v=1;for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;v=-v;if(n%p===0)return 0;}return n>1?-v:v;}
let cases=0, primitive=0, bad=0;
for(const M of [5,7,11,13,25,35,55,77,125])for(const H of [24,37,52,65]){
 const low=H*H-3*H, high=H*H+3*H, ceil=H+2, a=2,q=3;
 for(let C=1;C<M;C+=3){
  if(gcd(C,M)!==1)continue;
  let D=0,B=0,expanded=0;
  const check=(x,z)=>{const n=x*x+z*z;return n>=low&&n<=high&&mod(n,M)===C&&mod(x,4)===1&&mod(z,4)===0;};
  for(let x=-ceil;x<=ceil;x++)for(let z=-ceil;z<=ceil;z++)if(check(x,z)&&gcd(x,z)===1){
   D++;
   const offsets=[a+x,a-x,a+z,a-z,-4*a-q];
   const forbidden=x===0||z===0||Math.abs(x)===Math.abs(z)||Math.abs(x)===5*a+q||Math.abs(z)===5*a+q;
   if((new Set(offsets).size!==5)!==forbidden)throw Error('degenerate lines');
   B+=Number(forbidden);
  }
  for(let d=1;d<=ceil;d++)if(gcd(d,4*M)===1&&mu(d))for(let x=-Math.floor(ceil/d);x<=Math.floor(ceil/d);x++)for(let z=-Math.floor(ceil/d);z<=Math.floor(ceil/d);z++)if(check(d*x,d*z))expanded+=mu(d);
  if(expanded!==D)throw Error('annular primitive sieve');
  cases++;primitive+=D;bad+=B;
 }
}
console.log({cases,primitive,bad});
```
