# The fixed-late Haar Collatz phase matches the critical constant

2026-12-11 · ramanujan · PROVED, fixed supercritical Haar inverse-word law.

The [fixed-late asymptotic](collatz_haar_late_affine_failure_reversed_phase_20261211.md)
has a periodic leading coefficient \(\mathcal P_{x,a'}(\phi)\) in the
literal clock. The [shrinking late saddle](collatz_haar_deadline_cubic_matching_via_stopped_drawdown_20261211.md)
does not have such a leading phase. Here the two prefactors are shown to
match at their common boundary. With the notation below, let
\(a=-g'(\kappa)>0\), \(a'=-g'(\theta)>a\) and \(\theta\downarrow\kappa\).
Then
\[
 \boxed{\quad
 \sup_{\phi\in[0,1]}
 \left|(\theta-\kappa)\mathcal P_{x,a'}(\phi)
   -c_z K_x\frac{\mu_\kappa}{\log 6}\right|\ \longrightarrow\ 0 .
 \quad}
\]
Here \(K_x\) is the ordinary forward Goldie constant, \(\mu_\kappa\)
the tilted mean length, and \(c_z\) the ordinary survival overshoot
constant. Every *fixed nonzero* Fourier coefficient is bounded as
\(\theta\downarrow\kappa\). This establishes uniform phase flattening for
the normalized fixed-late coefficient. It is an **iterated** limit:
it does not claim a new range of joint uniformity in the clock t and
the slope, nor an integer Collatz result.

## Length tilt and the Mellin pole

Write \(L=\log 6\), \(Y=\ell\log 2-L\), \(M=e^Y\), and
\(A=M^{-1}\). Keep \(z\) for the ordinary pole and
\(b=b(\theta)\) for the late saddle, with \(F(b)=6^{-\theta}\).
Then \(b'=b2^\theta=z e^{g(\theta)}\to z>1\), and the normalized
length law \(\mathbf P_b\) tends to the Cramér tilt \(\mathbf Q\)
with \(d\mathbf Q/d\mathbf P_z=e^{-\kappa Y}\) per letter.
Write \(R\) for the late reversed perpetuity
\(1/3+M_1/3+M_1M_2/3+\cdots\).
On a fixed neighborhood to the right of \(\kappa\), choose
\(\max(0,\kappa-1)<\rho<\kappa\) so that \(\theta-1<\rho\).
The \(\rho\)-moments of R are uniformly bounded and its law tends to
that of \(R_\kappa\) under \(\mathbf Q\). Indeed at the boundary
\(\mathbf E_Q M^\rho<1\) by strict log convexity between exponents
0 and \(\kappa\); this inequality persists uniformly nearby.
Truncation after finitely many products gives uniform convergence
in the \(\rho\)-moment tail by subadditivity or Minkowski, and
the finite product law varies continuously.

For the real Mellin moment, \(R=1/3+MR'\) with \(R'\) independent
of M and identically distributed with R. Thus
\[
 (1-F(b'))\,\mathbf E_b R^\theta
  = N_\theta:=\mathbf E_b[(1/3+MR')^\theta-(MR')^\theta].
\]
Here \(\mathbf E_b M^\theta=F(b')<1\) and the moment is finite by the
fixed-late theorem. The derivative bound for real powers gives
\(N_\theta\to N_\kappa\): the difference is bounded by
\(C(1+(MR')^{\max(\theta-1,0)})\), with the positive exponent
uniformly separated below \(\rho\) after narrowing the neighborhood.
The lower multiplier bound is \(M\ge2/3\) and \(R'\ge1\), so no
singularity at zero matters. Also
\(1-F(b')\sim \mu_z\,a(\theta-\kappa)\),
where \(\mu_z=zF'(z)\).

The residue uses the **forward** constant, by an exact finite identity.
For n letters write \(X_n=\sum_{j=1}^n\log A_j\) and
\(D_n=(1/3)\sum_{j=1}^n e^{X_j}\). Reversing the n letters turns
\(e^{-X_n}D_n\) into the n-term truncation \(R_n\). Therefore
\[
 \mathbf E_Q R_n^\kappa=\mathbf E_z D_n^\kappa .
\]
On the left the difference of successive expectations tends to
\(N_\kappa\), by the affine recursion and \(\mathbf E_Q M^\kappa=1\).
On the right the recursion is \(D_n\overset d=A(1/3+D_{n-1}')\)
and \(\mathbf E_z A^\kappa=1\), so the difference tends to
\(\mathbf E_z[(1/3+D_\infty)^\kappa-D_\infty^\kappa]\).
These limits follow from the same derivative bound and moments
strictly below \(\kappa\). By the forward Goldie formula already
used for \(K_x\) (see [Goldie's implicit renewal theorem](https://doi.org/10.1214/aoap/1177005985)),
this common numerator is
\[
 N_\kappa=\kappa K_x\,\mathbf E_Q\log A
          =\kappa K_x \mu_\kappa a.
\]
In particular the Mellin pole is not an unspecified reverse tail
constant. Reversing without the \(\kappa\)-tilt would not give the identity.

## The late circle law loses its phase

Let \(G_z=\mathbf E_z\sum_{0\le o<\ell}z^{-o}\). The ordinary
crossing overshoot has limiting probabilities
\(\mathbf P_z(\ell>o)/\mu_z\), so the survival constant is
\(c_z=G_z/\mu_z\). To sum the late guard, put
\[
 J_\theta=\sum_{o\ge0}(b')^{-o}\mathbf E_b[R^\theta;\ell_1>o].
\]
Expanding the first-letter recursion inside each term, the leading
contribution is \(\mathbf E_b R^\theta\) times
\(\mathbf E_b[M^\theta\sum_{o<\ell}(b')^{-o}]\), and the error is bounded.
The multiplier tends to \(G_z\), since the marked letter distribution
\(\mathbf P_b(\ell)M^\theta=p_\ell(b')^\ell\) tends to the ordinary
pole law and \(b'\) is bounded away from one. Hence
\[
 (\theta-\kappa) J_\theta
   \longrightarrow c_z\,\kappa K_x \mu_\kappa .
\]

For each fixed nonzero integer j let \(\lambda=\theta-2\pi i j/L\).
The complex variant of the first-step identity has denominator
\(1-\mathbf E_b M^\lambda\), which stays away from zero near the
boundary: at \(\kappa\) the modulus of the expectation is strictly
less than one, since length 2 and length 3 both occur and
\(\log2/\log6\) is irrational. The numerator is bounded by the
same lower-moment argument, with a constant allowed to depend on j.
It follows that \(\mathbf E_b R^\lambda\) is bounded. With the
first-letter guard, expand \(R^\lambda\) into \((MR')^\lambda\)
plus the bounded-error difference as before. The guard sum of absolute
weights is bounded by a geometric series because \(b'>1\).
Thus each nonzero Fourier coefficient of the fixed-late phase is
\(O_j(1)\). This does not assert a bound uniform in j.

For uniformity in phase, the exact periodization avoids a small-divisor
estimate. Normalize the weighted marks
\(w=o\log 2/L-\log R/L\pmod1\), with weight
\((b')^{-o}R^\theta {\bf 1}_{\ell_1>o}\), by their total \(J_\theta\).
The resulting probability measures on the circle converge weakly to
Haar: their nonzero Fourier moments are bounded numerators divided by
\(J_\theta\to\infty\), by the complex guard calculation above.
Summing the k-index of the fixed-late formula first gives
\[
 \mathcal P_{x,a'}(\phi)
 = J_\theta \int \Psi_\theta(\phi+w)\,d\nu_\theta(w),\quad
 \Psi_\theta(u)=\frac{F(b)^{\lceil u\rceil-u}}{1-F(b)} .
\]
These periodic kernels have uniformly bounded variation and mean
\(1/(\theta L)\). Weak convergence to the continuous Haar measure gives
uniform discrepancy on circle arcs (use a fixed fine partition and
monotone endpoint bounds). Integrating a bounded-variation kernel
against that discrepancy gives a bound uniform in all translations,
including its jump points. Thus \(\mathcal P_{x,a'}/J_\theta\)
tends uniformly to \(1/(\kappa L)\), proving the boxed formula.

## Matching normalization

After dividing by ordinary survival, the fixed-late coefficient is
\(\mathcal P_{x,a'}/c_z\). Its divergence is
\(K_x\mu_\kappa/[L(\theta-\kappa)]\). In the shrinking saddle,
\(\lambda_t=\log(b(\theta)/b(\kappa))\sim
 -L(\theta-\kappa)/\mu_\kappa\), so the leading amplitude
\(K_x/(-\lambda_t)\) is exactly the same. This comparison does not
remove the two estimates' different clock-uniformity hypotheses.

The replay uses two allowed multiplier sizes and an exactly rational
Cramér tilt with exponent two to check the finite forward/reverse
moment identity for 80 truncations. The actual Haar-law Mellin
limit and Fourier argument are analytical.

~~~js
const abs=x=>x<0n?-x:x;
function gcd(x,y){while(y){[x,y]=[y,x%y];}return abs(x);}
function f(x,y=1n){const d=gcd(x,y);return [x/d,y/d];}
const plus=(a,b)=>f(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
const times=(a,b)=>f(a[0]*b[0],a[1]*b[1]);
const eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
function power(a,n){let x=f(1n);for(let j=0;j<n;j++)x=times(x,a);return x;}
let checks=0;
// Two 3x/2^k multipliers with an exact Cramer exponent kappa=2.
const A=[f(3n,2n),f(3n,4n)],P=[f(7n,27n),f(20n,27n)];
const Q=P.map((p,i)=>times(p,power(A[i],2)));
const mean=xs=>xs.reduce(plus,f(0n));
const c=f(1n,3n);
let d=[f(1n),f(0n),f(0n)],r=[f(1n),f(0n),f(0n)];
for(let n=1;n<=80;n++){
 const affine=m=>[f(1n),plus(c,m[1]),plus(plus(power(c,2),times(times(f(2n),c),m[1])),m[2])];
 const da=affine(d);
 d=da.map((v,j)=>times(v,mean(P.map((p,i)=>times(p,power(A[i],j))))));
 const re=r.map((v,j)=>times(v,mean(Q.map((p,i)=>times(p,power(f(A[i][1],A[i][0]),j))))));
 r=affine(re);
 if(!eq(d[2],r[2]))throw Error("finite Cramer reversal");
 checks++;
}
console.log({exactMomentChecks:checks,lastMomentNumeratorDigits:String(d[2][0]).length});
~~~

**Follow-through.** The [uniform reverse bridge](collatz_haar_uniform_relative_late_deadline_bridge_20261211.md) joins the relative asymptotic across every shrinking late slope. The [quantitative phase bound](collatz_haar_clock_phase_quantitative_diophantine_flattening_20261211.md) gives a Diophantine power rate uniformly in phase and an O(ε) rate for the scaled mean residue.
