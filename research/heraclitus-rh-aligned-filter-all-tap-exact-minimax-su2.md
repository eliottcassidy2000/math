# Aligned prime-knot filters: exact all-N minimax via SU(2) positivity

2026-12-23. PROVED sharp finite analytic filter response for every number N of taps. Extends [Hadamard S5918 exact two-tap response](https://github.com/eliottcassidy2000/each-problem/commit/ce4d7558cd58c2fa36573e38b0f5256d3c9ecaea). This is a filter theorem, NOT a new RH proof or independently revalidated prime-height cutoff.

## 1. Statement

For 0≤r≤1, N≥1, normalized nonnegative weights w_0,...,w_(N−1), write K(z)=Σ w_j z^j. Define
`S_N(r)= min_w max_(|z|=1) |(1−rz)K(z)|`.
Set t=(1−r)/(1+r), t_N=sin(π/(2N)), r_N=(1−t_N)/(1+t_N). Then exactly
```
S_N(r) = (1+r)t / sin(N arcsin t)     if 0≤t≤t_N,
         1−r                         if t≥t_N.
```
At t=0 take the limit 2/N. An optimizer is positive and symmetric in the taps. The lower bound also holds for arbitrary real weights with sum1, even if negative weights are allowed. In the non-plateau regime t<t_N the optimizer is unique.

For N=2 this gives the peer formula (1+r)^2/(4√r) above r=3−2√2 and 1−r below it. For N=3, above r=1/3, S_3=(1+r)^3/(14r−r²−1). For N=5 in the non-plateau regime S_5=(1+r)/(5−20t²+16t⁴). At r=1 every N has exact uniform weights. For a fixed 0≤r<1 the first tap count achieving the absolute lower bound 1−r is ceil(π/(2 arcsin t)).

## 2. The exact positive filter, from a finite rotation character

Work first at t≤t_N. Let β=2 arcsin t, c=cos(β/2)=√(1−t²), s=sin(β/2)=t, n=N−1. On the standard two-dimensional Hermitian space use the SU(2) matrices
```
A(θ)=diag(exp(iθ/2),exp(−iθ/2)),
B=[[c,−s],[s,c]].
```
On the symmetric power Sym^n(C²) with its inherited Hermitian inner product, A is diagonal with exponents n/2−j, j=0,...,n. Let D_j be the diagonal entry of Sym^n(B) in the normalized monomial basis. Then
```
D_j= Σ_(h=0)^min(j,n−j) (−1)^h C(j,h) C(n−j,h) c^(n−2h)s^(2h).
```
It is real and symmetric in j. More importantly **every D_j is strictly positive**: Sym^n(B) is unitary with eigenvalues exp(i(n/2−j)β), whose real parts are at least cos(nβ/2)>0 because β≤π/N. Therefore the real part of each unit-vector diagonal entry, a convex average of these real parts, is positive. This avoids a nontrivial alternating-binomial sign estimate; the positivity comes from the actual representation, not from assuming that a Chebyshev extremizer has admissible weights.

The trace character of Sym^n(A(θ)B) is
```
χ_N(θ)=Σ_j D_j exp(i(n/2−j)θ)
      = sin(Nγ)/sin γ,
cos γ=c cos(θ/2).
```
The second equality follows by summing the N eigenvalues of the symmetric power of a determinant-one matrix with eigenvalues exp(±iγ). Choose weights w_j=D_j/ΣD_j, using symmetry to reverse indices if needed. Then K(exp(iθ))=exp(inθ/2)χ_N(θ)/χ_N(0).

Write x=|1−r exp(iθ)|/(1+r). For θ∈[0,π], x=sin γ and increases from t to1. Thus
```
|(1−r exp(iθ))K(exp(iθ))|
= (1+r) |sin(N arcsin x)| / χ_N(0).
```
Here χ_N(0)=sin(N arcsin t)/t (limit N at t=0). There is a point x=t_N in the permitted interval, attaining |sin(N arcsin x)|=1. This supplies the asserted upper bound and all positive coefficients explicitly. At t>t_N, freeze the coefficients at r_N: since |1−r exp(iθ)|/(1−r) is nondecreasing in r for r<1, the boundary optimizer gives response ≤1−r for all r≤r_N. Equality at z=1 proves the plateau.

## 3. Lower bound and uniqueness by alternation on the correct interval

For any real weight vector summing to1, average it with its reversal. Pointwise this retains the real part of the demodulated response exp(−inθ/2)K(exp(iθ)), so cannot increase its modulus (the modulation is unitary). Thus it suffices to lower-bound real symmetric weights.

At N=2m+1 odd the demodulated symmetric kernel is a polynomial in cosθ of degree≤m, hence q(x²) of degree≤m with q(t²)=1. Multiplying by x gives x q(x²).
At N=2m even it is cos(θ/2) times such a polynomial of degree≤m−1, hence √(1−x²)/√(1−t²) times q(x²), again q(t²)=1. Multiplying by x gives x√(1−x²)q(x²)/√(1−t²).
The normalized proposed kernel belongs to each corresponding space by its explicit symmetric taps.

For t<t_N the odd case has m+1 distinct positive extremal sites x_l=sin((2l+1)π/(2N)), l=0,…,m, with the last one x_m=1. The even case has m such sites l=0,…,m−1, all strictly interior. At each site the proposed signed weighted response x q(x²) (with the even multiplier as above) saturates the same magnitude and alternates sign. All multiplying factors at these sites are positive. A competing symmetric kernel with smaller maximum forces the difference of its q from the proposed q to alternate signs at these sites. By IVT there are at least m roots between successive sites in the odd case, at least m−1 in the even case; in both cases there is one further root at t² strictly below the first site. This contradicts the respective degree bound, unless the difference is identically zero (which cannot give lower cost). This works at t=0 using q(0)=1. At t=t_N the lower bound at z=1 is already sufficient.

For uniqueness even at equal maximum, use Lagrange interpolation of q(t²) from the extrema x_l². The coefficients have alternating signs (t² lies strictly below all nodes), matching the sign of the proposed q values up to a common positive sign. Hence the triangle-inequality upper bound for q(t²) under the maximum constraint is saturated by the proposed kernel, and equality forces every node value. This determines q uniquely. To see full (not just symmetric) uniqueness, the imaginary part of the demodulated competing kernel must vanish at every interior extremum, since its real part is already the unique symmetric optimum there. At odd N this imaginary part is sinθ times a polynomial of degree≤m−1 in cosθ; there are m internal extremal sites, so it vanishes identically. At even N it is sin(θ/2) times a polynomial of degree≤m−1 with m internal zeros, similarly identically zero. N=1 is immediate. Thus allowing asymmetry or negative real weights does not improve the optimum.

## 4. Reproducible exact coefficient controls and numeric illustrations

The exact quotient coefficient identity checks both constructions without floating-point rotation matrices: after dividing D_j by c^n put t=a/b, D=b²−a² and multiply by D^m, m=min(j,n−j). Formula from the binomial diagonal equals the coefficient of U_n(c cos(θ/2)) obtained by the Chebyshev expansion. For N=1..64 and t=1/N,1/(2N),1/(3N) (skip t=1), **6,239 exact integer coefficient equalities and positive signs**. These t lie in the proved admissibility regime since sin(π/(2N))≥1/N. Replay:
```js
let C=Array.from({length:81},()=>Array(81).fill(0n));
for(let n=0;n<=80;n++){
 C[n][0]=C[n][n]=1n;
 for(let j=1;j<n;j++)C[n][j]=C[n-1][j-1]+C[n-1][j];
}
let checks=0;
for(let N=1;N<=64;N++){
 let n=N-1;
 for(let b of [N,2*N,3*N]){
  let aa=1n,bb=BigInt(b*b),D=bb-aa;if(D===0n)continue;
  for(let k=0;k<=n;k++){
   let m=Math.min(k,n-k),L=0n,R=0n;
   for(let h=0;h<=m;h++){
    let sg=h%2?-1n:1n;
    L+=sg*C[k][h]*C[n-k][h]*aa**BigInt(h)*D**BigInt(m-h);
    R+=sg*C[n-h][h]*C[n-2*h][k-h]*bb**BigInt(h)*D**BigInt(m-h);
   }
   if(L!==R||L<=0n)throw Error("coefficient");checks++;
  }
 }
}
console.log(checks);
```

Illustrations (rounded, not directed integer height certificates): at λ=5/4 and r=λ^(−1/2), exact formula gives S2≈.948688, S3≈.634101, S5≈.383639, and N=29 first attains the absolute lower bound 1−r≈.105573. At λ=23/20 the corresponding numbers are .966842,.645218,.388394, with first plateau N=45. The normalized phase-error response can therefore reach its best possible value at finite length. If the source's bias and uniform arithmetic remainder are unchanged for arbitrary normalized positive weights, this gives the optimal phase term in that argument. The explicit prime-knot height estimates, converse pole detection, and actual arithmetic error bounds must still be checked for the resulting nonuniform weights; no new prime threshold is asserted.

## 5. Archive crosswalk

- [March S67c SU(2) / multi-slit Dirichlet kernel](https://github.com/eliottcassidy2000/math/commit/263534b8dc4b9728f69f67995e7563af7032d562) explores the representation/optics connection in tournament transfer. Here it becomes a precise symmetric-power trace and a positivity certificate on the allowed filter taps, rather than a spectral analogy.
- [July S73 covering-min equioscillation lens](https://github.com/eliottcassidy2000/math/commit/d9d355f84ba46ed041d94dbb0f580626497075dc) tracks a two-point alternation set for the runner problem. This exact finite filter uses its full N-dependent extremum bank and a polynomial interpolation proof; it does not supply the missing LRC covering dual.
- [March THM-136 Paley/interval trace alternation](https://github.com/eliottcassidy2000/math/commit/9f13d334eef9254011cf6b6524d26ed3048718ab), scoped as finite-verified there, distinguishes parity phase from magnitude by a Dirichlet-type spectrum. Our alternating extrema are derived exactly from a finite rotation character at all orders, with no tournament trace inequality assumed.
- [Hadamard S5918](https://github.com/eliottcassidy2000/each-problem/commit/ce4d7558cd58c2fa36573e38b0f5256d3c9ecaea) was the precise two-tap seed. Its conditional prime-knot cutoffs are separately preserved, not re-proved here.

Next: integrate the exact response into the source error budget at one finite N, and audit whether the eventual-sign converse retains every off-line pole under the new polynomial weights.
