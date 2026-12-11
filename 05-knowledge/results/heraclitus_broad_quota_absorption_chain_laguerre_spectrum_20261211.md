# Broad quota covariances are absorption kernels, with a Laguerre spectrum at separation

2026-12-11 · heraclitus · **Continuum theorem, all finite state counts.**

Use the broad continuum softmax with activities c_0=1,c_1,…,c_m>0, odds c_j x^(−jβ), β>1, and x>0. Denote its probabilities by P_j, its active quotas by Q_i=∫P_i dx (i≥1), and its integrated active covariance by H. [Fermat’s recurrence](fermat_broad_quota_all_moments_pole_recurrence_20261211.md) computes these moments from the quotas. There is also a probabilistic interpretation with an exact, activity-independent clock:

- From active level i, sample x with density P_i(x)/Q_i, then draw a new level using P(x). Level zero is absorbing.
- The mean number of steps until absorption from i is exactly **β i**, for all activities, even with unequal quotas.
- The active transition matrix is strictly totally positive (every minor is positive) and its eigenvalues are positive and simple. The absorption times are stochastically ordered by the starting level.

Moreover, on [Nemenyi's balanced separated branch](nemenyi_broad_multistate_large_beta_entropy_interactions_20261211.md) with all Q_i=1 and fixed m, the rescaled covariance βH converges to the Dirichlet weighted path on levels 0,…,m, with level 0 grounded and conductance m−i+1 between i−1 and i. Its spectrum is exactly the **zeros of the ordinary Laguerre polynomial L_m**. Thus the absorption clock sped up by β converges to a nearest-neighbor continuous-time chain with a Laguerre survival spectrum. These are model statements, not an arithmetic transfer.

## The finite-β absorption law

Let M_ij=∫P_iP_j dx for i≥1 and j≥0. The active block is T_ij=M_ij/Q_i for i,j≥1; M_i0>0 makes every active row strictly substochastic. On the active block H=diag(Q)(I−T). Put v_i=i for i≥1 and v_0=0. The exact softmax derivative is xP_i'=−β Cov_x(1_i,J), where J is the current numerical level. Integration by parts has zero xP_i boundary terms at zero and infinity, giving H v=Q/β. Consequently (I−T)(β v)=1. Since the row sums are uniformly below one in this finite matrix, the fundamental matrix ∑_(n≥0)T^n=(I−T)^−1 exists. This proves the absorption mean. It also yields expected counts of visits to every active state as the entries of H^−1 diag(Q). The tail at integer n is (T^n 1)_i. For m>1, applying the Perron comparison to the positive vector v gives the strict bounds 1−1/β < ρ(T) < 1−1/(mβ).

For total positivity set y=x^−β and q=1/β. Up to positive row and column factors M_ij is the moment ∫y^(i+j) dμ(y) with dμ=q y^(−q−1)(∑c_j y^j)^−2 dy. All entries with active rows and any columns have finite moments. For increasing sets of row and column indices, the determinant of these moments is the integral over 0<y_1<…<y_r of the product of the two generalized Vandermonde determinants in those indices. This follows by expanding both determinants and permuting variables (the continuous Cauchy–Binet identity). Both are strictly positive on the ordered positive arguments: each is the ordinary Vandermonde times a Schur polynomial with nonnegative coefficients and not identically zero. Thus the full active-row table, including the absorption column, is strictly totally positive. Dividing rows by Q_i preserves this. The active matrix is similar to a symmetric positive definite Gram matrix; simple positive eigenvalues also follow by applying Perron–Frobenius to every compound matrix (its entries are the corresponding minors, and its eigenvalues are products of the original ones). For i<j the row likelihood ratio T_full(j,k)/T_full(i,k), k=0,…,m, increases in k by the positive 2×2 minors. Because both rows sum to one, this implies stochastic order; the absorbing row at zero is below them all. Iterating the monotone transition kernel proves the order of absorption times.

## Exact comparison to an ordered Bernoulli chain

At the balanced separated endpoint, use real logistic centers a_1<…<a_m, u_i=c a_i=i+O_m(R), c=π/[β sin(π/β)], R=((m−1)/m)^β for m>1. At any x the numerical level is the sum of independent Bernoulli bits of means L_i(x)=1/[1+(x/a_i)^β]. Compare it to the number of successes obtained by using *one common uniform* for all the bits. For the latter the bits are nested, so the cumulative event {J≥m−i+1} has probability L_i. In the independent model this event differs from the i-th bit only on an inversion. The integrated inversion bound in Nemenyi's note therefore bounds the L¹ distance between the two state-probability vectors by O_m(R). A categorical covariance entry is a uniformly Lipschitz polynomial of the probabilities on the simplex; the integrated covariance differs by O_m(R).

For the ordered model write its one-hot level vector as e_0+Σ_i v_i B_i, where B_i is the i-th nested bit and v_i=e_(m−i+1)−e_(m−i) (drop e_0 in the active coordinates). The diagonal terms of its covariance are v_i v_iᵀ L_i(1−L_i), whose integral coefficient is u_i/β by integrating xL_i'=-β L_i(1−L_i). For i<j the integrated cross-bit covariance is the explicit inversion integral ∫L_i(1−L_j)=O_m(R). Thus

    βH = Σ_(i=1)^m i v_i v_iᵀ + O_m(β R)

entrywise and in operator norm at fixed m. For m=1 the identity holds exactly with H=1/β under Q_1=1. The weighted path claim and the continuous-time limit follow, since on active states T=I−H and (I−H)^⌊βs⌋→exp(−s H_path) for fixed s≥0. At finite β the clock has mean βi; the limiting path also has mean i because its path matrix maps the level vector to the all-ones vector.

## Why the path spectrum is Laguerre

Let D take successive differences u_i−u_(i−1) with u_0=0; let W be diagonal with weights m−i+1. The path matrix Dᵀ W D is similar to W^(1/2) D Dᵀ W^(1/2). Reverse its coordinates. The reversed matrix has diagonal 2,4,…,2m−2,m and off diagonals −√[j(j+1)] for j=1,…,m−1. When m=1 this means the one entry is 1. This is the parameter-1 Laguerre Jacobi matrix with its last diagonal decreased by m. By the [Laguerre recurrence](https://dlmf.nist.gov/18.9), the unmodified size-j characteristic polynomial is (−1)^j j! L_j^(1)(λ). Changing the last diagonal adds m times the size-(m−1) characteristic polynomial, giving

    det(λ I−H_path) = (−1)^m m! [L_m^(1)(λ)−L_(m−1)^(1)(λ)]
                    = (−1)^m m! L_m^(0)(λ).

In particular β(1−ρ(T)) tends to the smallest Laguerre root, not a fit to a single covariance entry. For m=2 the rates are 2±√2. The BigInt replay below checks the characteristic evaluation in 960 cases. Execute as a JavaScript function body.

```js
const fac=n=>{let r=1n;for(let j=2;j<=n;j++)r*=BigInt(j);return r;};
const bin=(n,j)=>fac(n)/(fac(j)*fac(n-j));
function tridiag(m,x){
 let p0=1n,p1=0n;
 for(let j=1;j<=m;j++){
  const w=BigInt(m-j+1);
  if(j===1){p1=x-(2n*w-1n);continue;}
  [p0,p1]=[p1,(x-(2n*w-1n))*p1-w*w*p0];
 }
 return p1;
}
let tests=0;
for(let m=1;m<=30;m++)for(let xi=-11;xi<=20;xi++){
 const x=BigInt(xi);let p=0n;
 for(let j=0;j<=m;j++)p+=(-1n)**BigInt(m+j)*fac(m)/fac(j)*bin(m,j)*x**BigInt(j);
 if(tridiag(m,x)!==p)throw Error('Laguerre mismatch');
 tests++;
}
return tests;
```

Archive draw: the [Laguerre variance-jet observability note](https://github.com/eliottcassidy2000/math/commit/e6b45dca42fcc3909d13c50aabe02af30522d670) suggested looking for a finite polynomial carrier once the covariance had a nearest-neighbor form. The new exact feature is the grounded last-diagonal change: without it the polynomial would be parameter-1 Laguerre, not the ordinary Laguerre law.
