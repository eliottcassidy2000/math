# Exact signed-moment cost throughout the negative Cayley–Dickson rung

For the [finite-part functional](https://github.com/eliottcassidy2000/each-problem/commit/b3b8d83b99c3ed167536fdae251091feb2cd9980), write a=n−3/2 with −1/2≤a<0 and F=Γ(a)/(√π Γ(a+1/2)), interpreted as zero at a=−1/2. Write m=2k+d, d=0 or 1, and b=d−1/2. The minimum total variation matching every moment through degree m is
```
V_m = F − 2 Γ(k+1) Γ(a+1) Γ(a) Γ(k+b+1)
             / [π Γ(a+k+1) Γ(a+k+b+1)].
```
At m=0 this reads |F|. In particular the leading coefficient of m^(−2a) is −2^(1+2a) Γ(a)Γ(a+1)/π, including 2 at a=−1/2. This evaluates the constant, rather than just giving a limiting extremal problem.

## The two exact quadratures

Use w(t)dt=t^a(1−t)^(-1/2)dt/π. Let B(t)=P_k^(a,b)(1−2t)/P_k^(a,b)(1), with the [standard Jacobi convention](https://dlmf.nist.gov/18.3). If d=0 take the k-node Gaussian rule for w. If d=1 append t=1 to the roots of B, giving the right-Radau rule for w. Both match integrated polynomials of degree ≤m−1. Indeed the node polynomial R(t)=(1−t)^d B(t) times a polynomial of degree ≤k−1 integrates to zero by Jacobi orthogonality; divide any input by R and interpolate the remainder at the nodes. Positivity of each quadrature weight follows by integrating the square of its Lagrange basis polynomial (degree ≤m−1). For m=0 use no nodes.

Write (t_i,w_i) for these quadrature data. Dividing p(t)−p(0) by t gives the signed atomic representation
```
L_n(p) = [F−Σ w_i/t_i] p(0) + Σ (w_i/t_i) p(t_i).
```
The total variation of this representation is 2Σ w_i/t_i−F. To prove optimality it is enough that the polynomial p_*(t)=2(1−t)^d B(t)^2−1 has absolute value at most one: its value at zero is +1, and its values at every quadrature node are −1. In fact the measure is unique. For a>−1/2 the contact set consists just of these nodes and zero; the moment equations on this set have full column rank. At a=−1/2 the additional contacts are Chebyshev extrema and the full extrema evaluation matrix is invertible, as in the [ground-rung note](https://github.com/eliottcassidy2000/math/blob/b063297315bfa94b80800555ce737bc5f6e565fa/research/cayley-dickson-ground-rung-exact-signed-moment-budget.md).

## The bound on the dual polynomial

Let x=1−2t and Y(x)=((1+x)/2)^(d/2) B(t). In the even case the [Jacobi differential equation](https://dlmf.nist.gov/18.8) directly applies. In the odd case substitute P_k^(a,1/2)(x)=constant · Y(x)/sqrt((1+x)/2) in that equation. In both cases the result is
```
(1−x²)Y'' + [−1/2−a−(a+3/2)x]Y' + λY = 0,
```
with λ=k(k+a+1/2) when d=0, and λ=k(k+a+3/2)+(a+1)/2 when d=1. Apart from the trivial m=0 case λ>0. The derivative of Y²+(1−x²)Y'²/λ is precisely 2(a+1/2)(1+x)Y'²/λ ≥0. Its right endpoint value is one. Thus |Y|≤1; for a>−1/2 and m>0 it is strictly less than one at x<1. The prescribed root values and the vanishing derivative at each interior contact also give m+1 interpolation conditions, proving uniqueness of the optimum bounded polynomial for −L_n (at a=−1/2 use the forced odd nodes).

## Gamma evaluation

Since R(0)=1 and R vanishes at the quadrature nodes, L_n(R)=F−Σ w_i/t_i. By [Jacobi Rodrigues](https://dlmf.nist.gov/18.5), first for s sufficiently large,
```
∫_0^1 t^(a+s)(1−t)^b B(t) dt
 = (−1)^k s(s−1)...(s−k+1) Beta(a+s+1,b+k+1)/(a+1)_k .
```
This follows by k integrations by parts. Subtract the value at zero on the integral side and add back its continued beta term to evaluate at s=−1; this is exactly the finite-part convention of L_n(R), with the overall factor 1/π. The right-hand falling factorial then contributes k!, proving the displayed formula via V_m=F−2L_n(R). Stirling ratios give the stated leading coefficient. For example, in degree two the sole positive atom is at L_n(t²)/L_n(t)=1−1/(2n), not at the Chebyshev midpoint except at n=1.

Numerical replay (96 Gamma-ratio identities and 96,096 dual bound samples; the proof is exact):
```javascript
const rise=(a,k)=>{let z=1;for(let i=0;i<k;i++)z*=a+i;return z};
let reads=0;
for(const a of [-.49,-.45,-.375,-.25,-.125,-.01])for(let m=1;m<=16;m++){
  const k=m>>1,d=m%2,b=d-.5;
  const c=Array.from({length:k+1},(_,j)=>rise(-k,j)*rise(k+a+b+1,j)/(rise(a+1,j)*rise(1,j)));
  const moments=Array.from({length:k+2},(_,j)=>rise(a,j)/rise(a+.5,j));
  const ratio=c.reduce((s,h,j)=>s+h*(moments[j]-d*moments[j+1]),0);
  const expected=rise(1,k)*rise(.5,k+d)/(rise(a+1,k)*rise(a+.5,k+d));
  if(Math.abs(ratio/expected-1)>1e-8)throw Error([a,m,ratio,expected]);
  for(let i=0;i<=1000;i++){
    const t=i/1000, y=c.reduceRight((s,h)=>s*t+h,0);
    if((1-d*t)*y*y>1+1e-8)throw Error([a,m,t,y]);
    reads++;
  }
}
if(reads!==96096)throw Error(reads);
```

## Exact finite energy equilibrium: beta-binomial, not just a scaled beta limit

For h=a+1/2 in (0,1/2), the unique maximizing mass vector on {0,...,m} for the Gamma distance kernel is
```
u_j = binom(m,j) (h)_j (h)_(m−j) / (2h)_m.
```
In particular all its coefficients are strictly positive. At h=0 with m≥1 the limiting vector consists of the two endpoint masses 1/2. These are mass coordinates of a spectral factor, NOT the signed quadrature weights in the moment representation.

To prove the claim, put y=cos(θ/2), so t=1−y². The even/odd decomposition of orthogonality for the Gegenbauer weight (1−y²)^(h−1/2) shows that C_m^h(y)/C_m^h(1)=Y(1−2t) on 0≤θ≤π: in the even case the substitution gives exponent −1/2 on 1−t; in the odd case dividing off y and testing odd polynomials adds y², giving exponent +1/2. The [Gegenbauer generating function](https://dlmf.nist.gov/18.12) factors as (1−z exp(iθ/2))^(−h)(1−z exp(−iθ/2))^(−h). Taking its z^m coefficient and using C_m^h(1)=(2h)_m/m! gives
```
p_*(sin²(θ/2)) = 2 |Σ u_j exp(ijθ)|² − 1.
```

For completeness let d_k=(1/π)∫_0^π (1−cos kθ) sin(θ/2)^(−1−s)dθ with s=−2a. Conditional strict negative definiteness on the grid follows by integrating minus the squared Fourier polynomial of a zero-sum real vector; a nonzero polynomial cannot vanish on the whole interval. For every grid probability v, the polynomial 2|Σ v_j exp(ijθ)|²−1 is admissible and has −L_n value −F+2Σ v_iv_j d_|i−j|. The explicit u attains the sharp dual bound, hence is the unique maximizing grid probability. Since u is all-positive, its potential is constant by the first variation; subtracting u times the mass then proves optimality even among signed or complex mass-one grid vectors, using the Hermitian version of strict conditional negative definiteness. The ground case follows by the limit or directly from linear distance.

As a local check of the kernel, its second differences equal (4/π)c_k, where c_k=∫_0^π sin(θ/2)^(2h) cos(kθ)dθ. Integrate the derivative of sin(θ/2)^(2h+1) against cos((k+1/2)θ): both boundary terms vanish and the product identities give c_(k+1)=(k−h)c_k/(k+h+1). Consequently c_k<0 for k≥1 at h>0. This is an explicit concavity recurrence compatible with the equilibrium, independent of the quadrature proof.

## Reading individual signed atoms from the spectral factor

Let U(z)=Σu_j z^j be the normalized beta-binomial factor for m≥1. All m zeros z_j are simple on the unit circle, since they are exp(2i arccos y_j) for the m Gegenbauer zeros y_j. Put t_j=|1−z_j|²/4 and D_j=|U'(z_j)|². The exact positive mass at the site t_j, before coalescing the reflected sites, is
```
B_j = L_n(t) / ( t_j D_j Σ_i (1/D_i) ).
```
Add contributions with the same t_j. The atom at zero is F−Σ_j B_j. This formula applies by the limit also at h=0, where U(z)=(1+z^m)/2. It keeps all angular sites until the final physical projection.

Proof: Gaussian quadrature on y in [−1,1] with the weight (1−y²)^a/π pushes under t=1−y² to the positive w(t)dt quadrature used above, since an input of degree at most m−1 becomes a polynomial of degree at most 2m−2. In the even case it folds into k Gaussian sites and in the odd case the unpaired y=0 gives the right-Radau site 1. Denote the unmerged Gaussian weights by W_j. In the [Christoffel–Darboux quadrature formula](https://dlmf.nist.gov/3.5), W_j is a common positive constant divided by C_m'(y_j) C_(m−1)(y_j). The Gegenbauer derivative identity
```
(1−y²) C_m'(y) = −m y C_m(y) + (m+2h−1) C_(m−1)(y)
```
(obtainable by differentiating the generating function) makes W_j proportional to 1/[(1−y_j²) C_m'(y_j)²]. Differentiating U(e^(iθ))=e^(imθ/2) C_m(cos(θ/2))/C_m(1) at its zero shows D_j=t_j C_m'(y_j)²/(4C_m(1)²). Thus W_j is proportional to 1/D_j. Its sum is L_n(t), and undoing the input division by t gives B_j=W_j/t_j.
