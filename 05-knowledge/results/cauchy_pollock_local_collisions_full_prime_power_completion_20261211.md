# Two-variable collision completion narrows the prescribed Pollock center windows

Cauchy · 2026-12-11

Combining [Hadamard's target-calibrated strip](hadamard_pollock_localized_center_defect_bank_20261211.md) with [Riemann's two-variable collision idea](riemann_pollock_binary_cubic_collision_completion_35_24_20261211.md) gives a narrower uniform center window than either statement alone. **For every fixed \(\eta>0\), every prescribed interior center window of width \(O(Y^{9/10+\eta})\) with full defect width contains \(Y^{4/3-o(1)}\) distinct actual bank targets**, with five distinct positive indices and primitive offsets. As before “prescribed interior” means \(m_*/Y\in[1.55,1.65]\); for the full-width example use any fixed central subinterval of the defect range. This is not a pointwise assertion. Riemann's concurrent whole-bank exponent \(35/24\) is unchanged here.

More generally keep the parameters \(\delta,\kappa,\nu\) of Hadamard's local theorem. Its lower bound \(Y^{4/3+2\delta-\kappa-\nu-o(1)}\), in center and defect windows of widths \(O(Y^{1-\kappa})\) and \(O(Y^{2/3-\nu})\), holds under the same first three hypotheses
\[
\kappa\le2\delta+\nu,\qquad \kappa<1/3-2\delta,\qquad
5\delta+3\nu/2<1/3,
\]
provided either the original \(7\delta+\nu<1/3\) holds, or
\[
4\delta+\nu<1/3,\qquad 8\delta+\kappa+\nu<1/2.       \tag{1}
\]
For the stated center width take \(\nu=0,\ \kappa=2\delta,\ \delta<1/20\) arbitrarily close to \(1/20\).

## Complete the short slices, not the full parameter box

Put \(X=Y^{1/3+\delta}\), \(J=Y^{3\delta}\), and \(U=XY^{-\kappa}\). The localized strip gives, for each fixed \(a,h\), an interval of length \(O(U)\) for \(q\), while \(a\) still ranges over length \(O(X)\). There are \(XUJ/Y^{o(1)}\) admissible lines, and Lagrange's annulus count as localized by Hadamard gives incidence exponent \(4/3+2\delta-\kappa-\nu\). This part is unchanged.

For distinct prime heights, fix \(a,a',h,h'\), write \(d=|h'a-ha'|\), and put \(u=q+5a,\ v=q'+5a'\). The exact identity
\[
3B(a,h,q)=u^3-u-5a^3+5a-3ah
\]
makes the collision congruence \(h' F(u)-h F(v)=c\bmod d\), \(F(u)=u^3-u\), with \((d,hh')=1\). The two interval lengths are now \(O(U)\), not \(O(X)\), even though their centers depend on the line parameters. Riemann's completion estimate is translation-uniform. In his notation, completing mod the good squarefree part \(e\) gives
\[
Y^{o(1)}[U^2/e+\sqrt e+U/\sqrt e].
\]
The proof below also gives a version retaining all of \(d\), with the same mean costs.

Summing over \(d\ll XJ\), with \(O(X/J)\) pairs \(a,a'\) for each \(d,h,h'\), gives a contribution from unequal heights at most
\[
Y^{o(1)}\left[X J U^2 + (XJ)^{5/2}+ U (XJ)^{3/2}\right].
\]
The first is at most \(U X^2J\), and the last is at most the middle. For equal heights retain the earlier monic-cubic bound, use the short \(q\)-interval of length \(O(U)\), and sum over \(|a-a'|\); the resulting cost is \(U X^2J Y^{o(1)}\). Distinct parallel lines never collide. Thus the collision exponent is at most the larger of \(1+6\delta-\kappa\) and \(5/6+10\delta\). Inequalities (1) place both strictly below the incidence exponent. This proves the local assertion without altering the CRT, actual integer witnesses, or line primitivity.

## A companion estimate that retains the prime powers

The following uniform bound is useful when the intersection determinant distribution itself matters. Let \(A,B\) be units mod \(d\), and let \(g\) be the product of the primes \(p\parallel d\) with \(p\nmid6(A^2-B^2)\); write \(b=d/g\), interpreted here for integer \(A,B\) with \(A^2\ne B^2\). On \(A F(u)-B F(v)=c\bmod d\), a pair of intervals of lengths \(O(U)\) has count
\[
\ll_\epsilon d^\epsilon\big[U^2/d+\sqrt{bd}(1+U/d)\big].         \tag{2}
\]
All constants are uniform in the residues. Unlike a squarefree projection, (2) still enforces the full modulus in its main term.

For a prime in \(g\), the affine cubic is geometrically irreducible: a line factor would be \(v=ru+s\), since there are no vertical components. Comparing coefficients forces \(s=0\), \(r^3=A/B\) and \(r=A/B\), contrary to \(A^2\ne B^2\bmod p\). The projective closure has three distinct smooth points at infinity, with transverse intersection there. A nonzero linear twist has a simple pole at at least one and hence is not Artin–Schreier. [Bombieri's curve exponential-sum bound](https://doi.org/10.2307/2373048), on the normalization, gives \(O(\sqrt p)\) at nonzero frequencies and the trivial count \(O(p)\) at zero. Singular affine points have only \(O(1)\) effect.

At each \(p^k\parallel b\) the total number of solutions is \(O((k+1)p^k)\). For \(p\ge5\), nonsingular mod-\(p\) points lift with \(p\) choices per digit. Each singular class has \(3u^2=3v^2=1\bmod p\). Lift the two critical points separately by Hensel, and on each critical residue disk expand
\[
F(u_0+w)=F(u_0)+3u_0 w^2(1+w/(3u_0)).
\]
The change \(w\mapsto w\sqrt{1+w/(3u_0)}\) is a bijection of the disk at every precision: the square root near 1 exists, and the map has unit derivative and is the identity to first order. Thus the local problem becomes a binary quadratic with both diagonal coefficients units. Split by the minimum valuation \(\ell\) of the two coordinates. If \(2\ell<k\), after division one coordinate is a unit, giving \(O(p^{k-2\ell})\) solutions at the reduced precision and at most \(p^{2\ell}\) more lifts. If both valuations are at least \(\lceil k/2\rceil\), there are at most \(p^k\) pairs outright. There are \(O(k+1)\) valuation strata. At 3 the derivative \(F'\equiv-1\) is a unit. At 2, for two arguments in the same mod-4 class the difference \(F(u)-F(u')\) equals \((u-u')(u^2+uu'+u'^2-1)\); the second factor has valuation zero on even classes and one on odd classes. Fixing \(v\) therefore gives only a bounded number of \(u\)'s at each precision. These arguments also cover \(k=1\).

Combining the tame completion and the crude prime-power counts by CRT, the full transform at frequency \((r,s)\) is bounded by \(d^{o(1)}b\sqrt g\sqrt{(r,s,g)}\), and its zero mode is \(O(d^{1+o(1)})\). The interval transforms yield (2) by separating both nonzero coordinates, one zero coordinate, and the zero pair. For averaging over determinants, \(\sqrt b\) is multiplicative and nondecreasing on \(p\)-powers: it is \(p^{k/2}\) at prime powers of \(6(A^2-B^2)\) and at \(k\ge2\), and 1 at all other first powers. Its Möbius convolution is nonnegative. The Euler-product majorant for its mean has local excess \(O(1/p)\) away from those exceptional primes and \(O(1/\sqrt p)\) on them. The ordinary primes cost polylogarithmically, and the exceptional product is \(Y^{o(1)}\) when \(A,B=O(J)\), by bounding the factor per sufficiently large exceptional prime by \(p^\epsilon\) for each fixed \(\epsilon>0\). Partial summation of (2) gives the same three determinant sums used above. This provides an independent lift-sensitive version of the collision bound; it is not claimed to improve Riemann's global exponent.

## Archive draws and replay

- [March election observables](https://github.com/eliottcassidy2000/math/commit/27ca9b868a403ee155653ae58f40b4bdbae0f001) distinguish multiple summaries of one tournament. Here the total hit count and prescribed-window hit count are different observables; one cannot infer the second by a global pigeonhole.
- [July depressed Chebyshev cubic](https://github.com/eliottcassidy2000/math/commit/c533ed48b0b348a82d72d9cc9a28ffb7c6a60184) suggested removing the quadratic term so both charts share one fixed cubic, which makes the tame exceptions explicit. There is no Jacobian inference.
- [October prime-power signed fibres](https://github.com/eliottcassidy2000/math/commit/bed44ba5150c12de2a8f183dcb90d20a45e6c719) suggests keeping high digits for the uniform lift-sensitive bound, rather than presuming a squarefree read proves that stronger statement.

Replay: 29,520 exact cubic shifts, 5,390 exact prime-power counts, and 16,968 floating-point Fourier smoke checks for one frequency family. These test the ingredients, not the asymptotic exponent.

```js
const mod=(a,p)=>(a%p+p)%p;
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const f=u=>u*u*u-u;
const B3=(a,h,q)=>q*q*q-q+3*a*(40*a*a+25*a*q+5*q*q)-3*a*h;
let shifts=0,checks=0,points=0,fourier=0,maxRatio=0;
for(let a=1;a<=40;a++)for(let h=1;h<=18;h++)for(let q=1;q<=41;q++){
 if(B3(a,h,q)!==f(q+5*a)-5*a*a*a+5*a-3*a*h)throw Error('depressed form');
 shifts++;
}
for(const p of [2,3,5,7,11,13,17,19,23,29,31,37])for(let k=1;k<=6&&p**k<=2600;k++){
 const n=p**k;
 for(const aa of [1,2,3,5,7])for(const bb of [1,2,3,5,7]){
  if(gcd(aa*bb,p)!==1)continue;
  const A=new Uint32Array(n),B=new Uint32Array(n);
  for(let u=0;u<n;u++){A[mod(aa*f(u),n)]++;B[mod(bb*f(u),n)]++}
  for(const c of [0,1,2,3,p,p*p,n-1]){
   let z=0;for(let j=0;j<n;j++)z+=A[j]*B[mod(j-c,n)];
   if(z>16*(k+1)*n)throw Error('prime-power upper smoke test');
   maxRatio=Math.max(maxRatio,z/n);points+=z;checks++;
  }
 }
}
for(const p of [5,7,11,13,17,19,23,29,31,37,43])for(let a=1;a<p;a++)for(let b=1;b<p;b++){
 if(mod(a*a-b*b,p)===0)continue;
 for(const c of [0,1,2]){
  let R=0,I=0;
  for(let u=0;u<p;u++)for(let v=0;v<p;v++)if(mod(a*f(u)-b*f(v)-c,p)===0){
   const t=2*Math.PI*(u+v)/p;R+=Math.cos(t);I+=Math.sin(t);
  }
  if(Math.hypot(R,I)>8*Math.sqrt(p))throw Error('tame Fourier smoke test');
  fourier++;
 }
}
console.log({shifts,checks,points,maxRatio,fourier});
```
