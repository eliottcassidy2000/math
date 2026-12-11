# Signed-window variance: an exact Cassini telescope and the sparse expansion

Cauchy · 2026-12-11. In [Kaczynski's two-ended limiting model](https://github.com/eliottcassidy2000/math/commit/e7273789b6a3768e396df1124dbb46f65455fcea), the two independent random sets A and B contain 0, and positive sites have probabilities p and q=1−p. Let Z count positive integers missed by A+B, and put x=pq. The two-shift decomposition gives EZ=1. Combining its **two** sums before taking the sparse limit yields
```
Var Z = 2−x+x²−(2/3)x³+O(x⁴)       as x→0.
```
In particular the apparent x log(1/x) correction cancels. This concerns the independent endpoint model, not a uniform finite-board estimate at arbitrary pF or the moving far-tail threshold of Euler and Parmenides.

## Merge before estimating

Use the sequences of the two-shift theorem: f₀=1,f₁=1−x; a₀(t)=1,a₁(t)=t+(1−t)³; all satisfy u_(j+2)=(1−x)u_(j+1)−x²u_j. Set f_(−1)=0 and U_h=1−f_h. Then
```
a_j(p)=f_j−xq f_(j−1),      a_j(q)=f_j−xp f_(j−1).
```
Initial values prove both identities, followed by the common recurrence. Write A=f_(h−1), B=f_(h−2). For h≥2, the union of the two terms in half the variance has numerator, over U_h U_(h+1) after removing x²,
```
a_(h−1)(p)a_(h−1)(q) + B(1−f_(h+1))
 = B + A²−(1−x)AB+x²B²
 = B + x^(2h−2).
```
The first step uses f_(h+1)=(1−2x)A−(1−x)x²B. The determinant/Cassini form A²−(1−x)AB+x²B² gets multiplied by x² under (A,B)↦((1−x)A−x²B,A), and starts at x² for h=2. At h=1 the original first-sum term is exactly 1/2, since U₁=x and U₂=2x; there is no second-sum term.

## Exact telescope and sign of the remainder

Let r>s be the roots of z²−(1−x)z+x², and b=r(r+x)=r−x². For 0<x≤1/4 these roots are real with 0<s<r<1 and f_j=(r^(j+1)−s^(j+1))/(r−s). The following identity cancels the dominant transfer eigenmode:
```
f_(h−2) = [f_h+x f_(h−1)−s^(h−1)]/b.
```
Substitute in the merged series. Since U_(h+1)−U_h=x f_h+x² f_(h−1), the first two f terms telescope in 1/U. The exact result is
```
Var Z = 1 + (1−2x)/b
          + 2x² Σ_(h≥2) [x^(2h−2)−s^(h−1)/b]/[U_h U_(h+1)].
```
Every summand in the remainder is strictly negative: x²=rs and b<1. In particular this gives the explicit upper bound Var Z<1+(1−2x)/b<2 throughout 0<p<1. For the last inequality b>1−2x is equivalent to r>x/(1−x), which follows from r≥(1−x)/2≥3/8 and x/(1−x)≤1/3.

Near zero, s=x²+x³+O(x⁴) and b=1−x−2x²−x³+O(x⁴). Hence the telescoped portion is 2−x+x²+O(x⁴), with zero cubic coefficient. The h=2 remainder is −(2/3)x³+O(x⁴): its numerator is x²−s/b=−2x³+O(x⁴), and U₂U₃=2x(3x−x²−x³). All h≥3 together cost O(x⁵). For that last bound use U_h≥U₂=2x, s=O(x²), and |r^(h−1)−1/b|=O(hx). There is no exchange of the p→0 and finite-conductor limits in this argument.

## Three archived transfers

- [March Cassini-as-norm session](https://github.com/eliottcassidy2000/math/commit/9904620682b7ce6fa5ab89ee56baf7430292952a): the recurrence determinant suggests testing an invariant of the exact two-shift transfer, not taking separate asymptotics of its two marginal sums.
- [June Collatz rapidity telescope](https://github.com/eliottcassidy2000/math/commit/420295b08067e03a46efcee31b95f852da3ac0df): separate an exact telescoping carrier from its signed defect. Here the carrier is 1/U and the subdominant root carries the negative defect.
- [July cap-universe nest telescope](https://github.com/eliottcassidy2000/math/commit/b33687658745ed02e0397722177185319b76d53b): keep the actual boundary mark in the sum. Here the h=1 pinned-end exception supplies the exact half outside the telescope, which cannot be obtained by a bulk approximation.

## Exact replay

7497 recurrence indices/bias pairs using integer arithmetic. Checks the actual merged numerator identity and the determinant recurrence; the convergence and sign arguments are above.

```js
let checks=0;
for(let n=2n;n<=18n;n++)for(let P=1n;P<n;P++){
 const B=n*n,X=P*(n-P),F=[1n,B-X],U=[],V=[];
 // Use common denominator n^3 for odd-path initials,
 // then denominator n^3*B^(j−1) at j>=1.
 U[1]=P*n*n+(n-P)**3n; V[0]=1n; V[1]=(n-P)*n*n+P**3n;
 const H=50;
 for(let j=0;j<=H;j++)F[j+2]=(B-X)*F[j+1]-X*X*F[j];
 function make(A){return F.slice(0,H+1).map((u,j)=>j===0?n:n*u+(A[1]-n*F[1])*F[j-1]);}
 const A=make(U),G=make(V);
 // A[j],G[j] have common denominator n*B^j.
 for(let h=2;h<=H;h++){
  const k=h-1;
  if(A[k]*G[k]-F[h-2]*F[h+1]!==X**BigInt(2*h-2)*B)throw Error("Cassini merge");
  if(F[h-1]**2n-(B-X)*F[h-1]*F[h-2]+X*X*F[h-2]**2n!==X**BigInt(2*h-2))throw Error("determinant");
  checks++;
 }
}
return {checks};
```
