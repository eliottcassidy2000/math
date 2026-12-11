# A recursive unrestricted lower bound for quadratic Walsh repair

Starting with the [rank-ten floors 63 and 64](https://github.com/eliottcassidy2000/math/commit/659170678c8b2b4c162d9cc65636f1edc041646c), the radical-slice and Fourier-secant argument propagates to every higher even rank. In particular, the unrestricted rank-twelve floors are **291 and 286**, improving the pure rank-ten coset floors **253 and 255**. Iterating through rank 34 proves that every lift of a nondegenerate quadratic at any even rank ≥34 pays for more than **7.828%** of the full cube. These are lower bounds; no matching constructions or symmetry assumptions are involved.

Write u=2^(n/2), N=u², h=q+c with q(0)=0 and g=(−1)^h. Types ε=±1 are defined by sum g=εu; type + has the smaller odd support. Suppose b_+, b_- are floors in rank n−2. Put A=b_++b_-, d=b_-−b_+, and β=d/u. An affine restriction to r coordinates preserves the quadratic Walsh layer: summing the relevant Fourier coefficients and dividing by the size of the annihilator leaves divisibility by 2^(r−2).

## First: varying radical

In an (n−1)-flat where translation by a radical vector z toggles h, any two halves transverse to z have opposite nondegenerate types in dimension n−2. Let S be the exterior correction set on this flat, of size A+e. For each character ℓ with ℓ(z)=1 the signed difference between the two nonnegative slice excesses is the Fourier read of D=1_S+βg. The calibration is exact: the two Gauss sums are ±u/2 and the floor difference is d. Hence each such read has absolute value ≤e.

Projecting onto the z-antisymmetric part and applying Parseval yields
```
e² ≥ (1+4β)(A+e) + d².
```
Indeed on each z-pair the difference of D has absolute value 2|β| if no exterior correction is selected, and absolute value |1+2β| if one is selected; there is at most one exterior point per pair. The average over the 2^(n−2) transverse characters is the sum of those squared differences. Let ℓ₀ be the smallest nonnegative integer satisfying the displayed inequality.

## Then: the whole nondegenerate cube

For each nonzero y use the two hyperplanes of B(x,y). The one where h(x+y)=h(x) has constant radical y; splitting it transversely gives two rank-(n−2) slices of type ε, since their signed sums are equal and together carry all εu of the ambient sum. Its floor is C=A−εd. The other hyperplane has the varying radical, with floor A+ℓ₀. Write the full cost as s=(2A−εd)+e and use D=1_S+βg again, now on the full cube.

The corrected Fourier read Z_y=(−1)^q(y) D̂(y) is the constant-hyperplane excess minus the varying-hyperplane excess. Their sum is e, so
```
−e ≤ Z_y ≤ e−2ℓ₀.
```
The quadratic Fourier identity ĝ(y)=εu(−1)^q(y), and exterior sign g=1 on S, give the exact first and second sums over y≠0:
```
F = ε (u s + N d) − (2A+e),
G = N s + 2u d s + N d² − (2A+e)².
```
Here F=Σ Z_y by Fourier inversion against the quadratic sign and G=Σ Z_y² by Parseval. For lo=−e and hi=e−2ℓ₀ one must have
```
(N−1)lo ≤ F ≤ (N−1)hi,
G ≤ (lo+hi)F − (N−1)lo·hi.
```
The second bound is the secant-line bound on the square. Scan e≥ℓ₀ until all inequalities first hold; any true lift must have at least that size. There is no assumption that the first feasible moments come from a lift.

## Integer replay and transport to all higher dimensions

```js
let B=[63n,64n];
for(let n=12;n<=34;n+=2){
 const u=2n**BigInt(n/2), N=u*u, A=B[0]+B[1], d=B[1]-B[0];
 let ell=0n;
 while(u*ell*ell < (u+4n*d)*(A+ell)+u*d*d)ell++;
 B=[1n,-1n].map(eps=>{
  for(let e=ell;;e++){
   const s=2n*A-eps*d+e, F=eps*(u*s+N*d)-(2n*A+e);
   const G=N*s+2n*u*d*s+N*d*d-(2n*A+e)**2n;
   const lo=-e, hi=e-2n*ell;
   if((N-1n)*lo<=F&&F<=(N-1n)*hi&&G<=(lo+hi)*F-(N-1n)*lo*hi)return s;
  }
 });
 console.log(n,String(ell),B.map(String));
}
```
The first rows are 291/286 at 12, 1227/1211 at 14, and 5022/4986 at 16. Rank 34 gives 1345010332/1344989810. Partition a larger nondegenerate space into affine cosets of a nondegenerate rank-34 subspace and apply the poorer of the two floors on every coset. The rank-ten source also uses an additional ordered-pair budget to reach its starting floors; the recursion above does not use that additional inequality.

## Archive draws

- [Gauss-twisted Syracuse circulant](https://github.com/eliottcassidy2000/math/commit/5d754b1a67f494abf9143c5db8994c92a0e80016): retain the sign phase in the spectral transfer.
- [Parseval-simplex and Lonely Runner audit](https://github.com/eliottcassidy2000/math/commit/9497732367d7452707c3ab01ac316981a9939703): check the slice energy before treating it as uniform.
- [First even-shell moment for Smith digits](https://github.com/eliottcassidy2000/math/commit/980d5ce5122776f60a22c778c023118247c7992c): carry exact moments and let them constrain the next rank rather than extrapolating by symmetry.
