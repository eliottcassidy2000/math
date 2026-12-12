# Dirichlet GRH as a marked singular-value bound on unweighted tournaments

**Exact equivalence, not a proof of GRH.** The arithmetic signal in this route is the hyperbolicity of every central Jensen polynomial. The new finite bridge realizes a symmetric positive-semidefiniteness test as the same normalized singular-value bound, 1/2, on an explicitly marked part of an actual unweighted tournament. This differs from the [weighted prime-mass triangle route](https://github.com/eliottcassidy2000/translations/blob/main/dirichlet-grh/triangle-circulation.md).

## 1. A finite exact encoding

Let Q be a rational symmetric d×d matrix. Pick a positive rational c at least the maximum absolute row sum of Q, so every eigenvalue of Q belongs to [−c,c]. Set B=(cI−Q)/(2c). Then B is positive semidefinite unconditionally and has entries in [−1,1]. Its operator norm is (c−λ_min(Q))/(2c). Thus Q is positive semidefinite if and only if ‖B‖≤1/2.

Choose M even so that M(1+B_ij)/2 is integral for every block. Make two shores with d marked cohorts of size M in each shore, ordered cyclically within a cohort. For the i,j cross block, orient the first M(1+B_ij)/2 cyclic offsets from the left to the right and all other offsets backwards. Orient all within-shore comparisons arbitrarily to complete a tournament. Write C for the signed ±1 matrix of cross-shore arcs and U,V for the isometries that map coordinate i to the normalized indicator of its cohort on the left and right respectively. Direct row and column counting gives
```text
CV = M U B,      CᵀU = M V Bᵀ .
```
In particular B=UᵀCV/M. The normalized cross-shore matrix restricts to the marked singular modes with exactly the singular values of B; its other singular modes are outside this test. The decoding Q=c(I−2B) is exact with c and the shore markings retained.

Do not replace the marked norm by the full cross-shore norm. For Q=I and c=1, B=0, yet with M=2 every 2×2 block can be the same pattern with rows (1,−1) and (−1,1). The full normalized cross-shore norm is then d, although the marked inequality passes. The graph completion on each shore is likewise immaterial. If regular ambient boards are desired, apply the [opposite-port doubling](https://github.com/eliottcassidy2000/math/blob/2f4c5da2671cd539bc6dd0346bc89bcaea5bea22/research/paired_cyclic_regular_towers_recover_countable_tournaments_20261212.md): this keeps the whole original tournament on the apex outneighborhood, and recovers the full original skew matrix after dividing its antisymmetric compression by two.

## 2. The exact arithmetic test bank

For a nonprincipal primitive character χ, take the real entire even function
```text
F_χ(z) = Λ(1/2+iz,χ) Λ(1/2+iz,χ̄).
```
Here Λ is the usual entire completion of the primitive Dirichlet L-function. By the [functional equation and conjugation](https://dlmf.nist.gov/25.15), the product is even (the product of the two root numbers is one) and is real on the real axis. Its order is at most one, as for the completed factors by their standard growth bound, and its zeros are all real precisely when the nontrivial zeros of this character pair are on the critical line. For ζ use the entire even ξ(1/2+iz) itself. These primitive cases are the scope; finite imprimitive Euler factors do not add any zeros in the open critical strip.

By the classical Jensen criterion, F has all zeros real if and only if all its central Jensen polynomials
```text
J_n(t)= Σ_(j=0)^n binom(n,j) F^(j)(0) t^j
```
are real-rooted whenever nonzero. The [Griffin–Ono–Rolen–Zagier paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC6561287/) discusses the classical zeta correspondence. Here the forward direction uses only that a real entire function of order at most one with real zeros is in the Laguerre–Pólya class: in this even case, pair opposite Hadamard factors to approximate by real-rooted polynomials. The finite Jensen transform preserves real-rootedness by taking the reciprocal of F(D)t^n, first for real-rooted polynomial approximants F; the real linear differential factors preserve real-rootedness, as follows from Rolle's theorem and the endpoint behavior of the logarithmic derivative. For the reverse direction J_n(z/n) converges locally uniformly to F(z), by the Taylor series and coefficientwise convergence with bounds, and Hurwitz excludes nonreal zeros. Zero or constant tests need no graph.

For a nonconstant real polynomial J of actual degree d, let its d complex roots, with multiplicities, be r_l. Its real symmetric Hermite matrix is H_ab=Σ_l r_l^(a+b), 0≤a,b<d. Newton sums compute these entries from the coefficients. The matrix is positive semidefinite exactly when J is real-rooted. For real roots the quadratic form is a sum of squares. If there is a nonreal conjugate pair, interpolate a real polynomial of degree less than d that takes i and −i at the pair and zero at the other distinct roots. Its quadratic form is strictly negative. This deals with repeated roots without changing the criterion.

For j≥1, choose a rational symmetric H_j with operator error at most 2^(−j), and put Q_j=H_j+2^(−j)I. Then H is positive semidefinite exactly when every Q_j is. The shift is important at a vanishing minor. For each Q_j build the unweighted graph of §1. **Dirichlet GRH (including ζ) is equivalent to all these marked, normalized singular norms being at most 1/2**, for all primitive characters, Jensen degrees, and approximation levels. The actual degree of J is used; this is a logical equivalence, not a claim of an effective test that decides equality of arbitrary computed real coefficients or of a uniform bounded-size certificate.

The unresolved step is to use the arithmetic of the completed L-function to prove the norm bound collectively. The encoding accepts arbitrary rational inputs, including failures. For J=t²−1 it accepts; for J=t²+1, H=diag(2,−2), one marked singular value is 1, so it rejects. Neither balancing the tournament nor bounding some unmarked mode supplies the arithmetic step.

## Finite replay

All 343 symmetric 2×2 integer inputs with entries in [−3,3], using integer cross-arc counts and an exact squared-norm comparison.

```js
function test(){
 let checks=0;
 for(let a=-3;a<=3;a++)for(let b=-3;b<=3;b++)for(let d=-3;d<=3;d++){
  const c=Math.max(1,Math.abs(a)+Math.abs(b),Math.abs(d)+Math.abs(b));
  const M=4*c,K=[[c-a,-b],[-b,c-d]],W=Array.from({length:2*M},()=>Array(2*M));
  for(let i=0;i<2;i++)for(let j=0;j<2;j++)for(let x=0;x<M;x++)for(let y=0;y<M;y++)
    W[i*M+x][j*M+y]=((y-x+M)%M<2*c+K[i][j])?1:-1;
  for(let i=0;i<2;i++)for(let j=0;j<2;j++)for(let x=0;x<M;x++){
    let r=0,s=0;for(let y=0;y<M;y++){r+=W[i*M+x][j*M+y];s+=W[i*M+y][j*M+x];}
    if(r!==2*K[i][j]||s!==r)throw Error("not equitable");
  }
  const u=c*c-K[0][0]**2-K[0][1]**2,v=c*c-K[1][1]**2-K[1][0]**2,w=-K[0][1]*(K[0][0]+K[1][1]);
  const passes=u>=0&&v>=0&&u*v>=w*w;
  if(passes!==(a>=0&&d>=0&&a*d>=b*b))throw Error("wrong PSD test");
  checks++;
 }
 return checks;
}
if(test()!==343)throw Error("count");
```
