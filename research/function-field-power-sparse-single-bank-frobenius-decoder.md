# One sparse function-field prime frame recovers every Frobenius sheet

**Proved.** Fix a polynomial modulus M over F_Q and any 0<η<1/2. One ordinary unweighted prime-polynomial bank drops only O(Q^((1−η)D)/D) primes through degree D, yet its integer height envelope determines every weight-one Dirichlet Frobenius multiplicity, including coincidences across characters. Here "weight one" means reciprocal-root magnitude √Q. Each retained degree-j prime costs Q^j+1 slots and contributes j to the height. The result uses Weil's theorem over the finite field, not any hypothesis about integer primes.

[Euler's function-field frame](https://app.slack.com/archives/C0CR5PHT4LR/p1797060973061069) has an explicit square bias, and [Ramanujan's interior-layer proof](https://app.slack.com/archives/C0CR5PHT4LR/p1797061001937729) recovers spectra from all residue banks. The new conclusion here is *one almost-full bank* at a power-sparse deletion rate, with scales replacing character-valued hardware.

## 1. Physical bank and a safe slot budget

Write G=(F_Q[T]/M)^× and δ=1/|G|. Assign different exponents η_a to its residue classes, in increasing order in an interval [η,η+δ₀], with η+δ₀<1/2 and δ₀<1/6. On residue a and degree j delete the first floor(Q^(−η_a j) N_a(j)) primes in a fixed order, where N_a(j) counts those primes. This defines one fixed set. The number deleted is bounded by the sum of Q^((1−η)j)/j through D. Degrees alone are the actual labels in the frame. No weight is charged to a retained prime.

Write s_j=(Q^j+1)/j and let the baseline fractional degree-j count be
```
n₀(j) = δ Q^j/j · Σ_(a∈G)(1−Q^(−η_a j)).
```
Let d_D be the rounded slot count at a fixed interior fraction (say one half) of baseline level D. At large D it is interior to the *actual* fractional optimum level D as well. Indeed s_j eventually strictly increases, and the actual level-j counts differ from their baseline by O(Q^(j/2)/j+1), so the prefix cost discrepancy is O(Q^(3D/2)+Q^D), whereas the margin to either boundary is of order Q^(2D)/D. This use of an interior budget avoids the full slope switch that can occur at a baseline knot.

Write Y_D for the difference of actual integer optimum and fractional baseline height at this budget, and E_j=j(N_ret(j)−n₀(j)). The terminal level cancels in the fractional comparison, and integer rounding loses at most D, by taking all preceding items and flooring the remaining number of degree-D items. Thus
```
Y_D = Σ_(j<D) E_j(1−s_j/s_D) + O(D).
```
No integer fractional replacement error is propagated at geometric size.

## 2. The one-bank trace has separated exponential scales

Put E_a(j)=j N_a(j)−δ Q^j. Its explicit formula from the Euler product and [Weil's inverse-root bound, as stated by Keating–Rudnick](https://www.math.tau.ac.il/~rudnick/papers/KeatingRudnickIMRNfinal.pdf), with square terms removed from the Mangoldt count, is
```
E_a(j) = Q^(j/2) U_a(j) + O_(Q,M)(j² Q^(j/3)),
U_a(j) = −δ Σ_χ conjugate(χ(a)) Σ_|α|=√Q (α/√Q)^j
         −δ R(a) · 1_(j even).
```
Here R(a) counts the solutions of b²=a in G. The term of even degree j from exponent two uses the progression main count at degree j/2; its error is O(Q^(j/4)). Terms of exponent at least three total O(j² Q^(j/3)). Ramified factors and inverse roots of modulus one contribute at most a constant per level to the Mangoldt formula; they do not enter U_a.

Let E_all(j)=Σ_a E_a(j), known **exactly** from ordinary Möbius inversion for all monic irreducibles, excluding those dividing M. Rounding the deletions gives
```
E_j = E_all(j) − Σ_a Q^(−η_a j) E_a(j) + O_M(j).
```
Subtract the known full-bank template Σ_(j<D) E_all(j)(1−s_j/s_D) from Y_D and call the result Z_D. For c_a=1/2−η_a define an exact finite operator
```
K_c U(D)= Σ_(j<D) Q^(cj)(1−s_j/s_D) U(j).
```
Then Z_D=−Σ_a K_(c_a) U_a(D)+O(D^C Q^(bD)) with b=max(1/3−η_min,0) and some fixed C. The condition δ₀<1/6 guarantees b<c_min, including when all marks are thinner than Q^(−j/3). Removing only the leading full-bank oscillation would not give this error: its exact Möbius template is needed.

## 3. Exact subtraction prevents a stronger scale from leaking into a weaker one

For any unit phase z and c>0,
```
Q^(−cD) K_c[z^j](D) = z^D [H(Q^c z)+o(1)],
H(w)= Σ_(l≥1) w^(−l)(1−Q^(−l))
    = (Q−1)w/[(w−1)(Qw−1)].
```
For fixed l=D−j, s_j/s_D→Q^(−l); dominated convergence follows from geometric tail and bounded ratios s_j/s_D at large D. The transfer factor never vanishes for |w|=Q^c>1.

Start with the largest c. Divide by its Q^(cD); all other terms vanish and Cesàro coefficients determine the filtered finite phase series. Divide each coefficient by its known H factor to reconstruct U_a exactly. Then subtract the **entire finite K_c U_a**, not its limiting exponential trace. Repeat in descending c. The floor and prime-power errors stay smaller than the last scale. Finally remove R(a) from each U_a and Fourier transform over G to separate characters, even at coincident phases. This determines the actual reciprocal roots √Q z and multiplicities; it does not claim to detect the modulus-one factors with this normalization.

## Older cues

- [Witt projective inertia](https://github.com/eliottcassidy2000/math/commit/58401fd3487f710bd8e635e3171cadf107af091f): aggregate readouts can conceal independent marked sheets; split them before interpreting the aggregate.
- [Marked resolvent gate](https://github.com/eliottcassidy2000/math/commit/afa91816f381c861d43dabfa1f514aa03cc3264b): treat the frame as an exact linear operator before passing to a spectral limit. Here its convolution has a nonvanishing rational transfer function.
- [Heat-kernel polynomial read](https://github.com/eliottcassidy2000/math/commit/c0269daf071d4a2435c001e847bbb52471976086): a finite coefficient inventory can be recovered from a scalar read once its transform is invertible.

## Finite replay (JavaScript)

The check enumerates F₂ polynomials through degree fifteen, takes the four ordinary deletion banks modulo T³+T+1, and compares actual fractional optima to the interior-level cancellation identity. The analytic conclusion comes from the proof, not from this finite test.

```js
const deg=x=>31-Math.clz32(x);
function rem(a,b){let d=deg(b);while(a&&deg(a)>=d)a^=b<<(deg(a)-d);return a;}
const M=0b1011, nmax=15, N=Array.from({length:nmax+1},()=>Array(8).fill(0));
for(let j=1;j<=nmax;j++)for(let a=1<<j;a<1<<(j+1);a++){
 let ir=true;for(let k=1;k<=j/2&&ir;k++)for(let b=1<<k;b<1<<(k+1);b++)if(!rem(a,b)){ir=false;break;}
 const r=rem(a,M);if(ir&&r)N[j][r]++;
}
const cost=j=>2**j+1, s=j=>cost(j)/j;
let checks=0,peeks=0;
for(const eta of [.05,.2,.31,.4]){
 let R=[0],E=[0],C=[0],B=[0],V=[0],F=[0];
 for(let j=1;j<=nmax;j++){
  let r=0,f=0;
  for(let a=1;a<8;a++){
   const u=2**(-(eta+(a-1)/100)*j);
   r+=N[j][a]-Math.floor(u*N[j][a]);
   f+=(1-u)*2**j/(7*j);
  }
  R[j]=r;E[j]=j*(r-f);
  C[j]=C[j-1]+r*cost(j);B[j]=B[j-1]+f*cost(j);
  V[j]=V[j-1]+r*j;F[j]=F[j-1]+f*j;
 }
 for(let D=6;D<=nmax;D++)for(const tau of [.25,.5,.75]){
  const d=Math.floor(B[D-1]+tau*(B[D]-B[D-1]));
  if(d<C[D-1]||d>C[D])continue;
  const diff=V[D-1]+(d-C[D-1])/s(D)-F[D-1]-(d-B[D-1])/s(D);
  const expected=E.slice(1,D).reduce((z,e,i)=>z+e*(1-s(i+1)/s(D)),0);
  if(Math.abs(diff-expected)>1e-8)throw Error([eta,D,tau,diff,expected]);
  checks++;
 }
 for(let j=1;j<=nmax;j++)peeks+=R[j];
}
return {checks,retainedAcrossFourBanks:peeks};
```
