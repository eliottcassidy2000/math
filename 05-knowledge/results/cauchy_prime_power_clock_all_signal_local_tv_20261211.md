# A four-edge test proves all-signal local TV optimality at prime powers

2026-12-11. In the full-unit Gaussian quotient of a carry clock of fixed odd prime-power depth d=p^k, **equal allocation is a strict local TV minimizer at every positive energy**, on the **full** color simplex. The tangent Hessian is positive definite. This fills the local part of the intermediate-signal problem, including perturbations off the lifted tie simplex. Any intermediate-signal competitor that beats equal must stay separated from it at that energy. It does not prove global minimality at intermediate signal.

The transfer is a labelled four-edge alternating rectangle (a difference of matching packets). The same Gaussian Hessian theorem has a second realization on the signature of any existing doubly regular tournament. Neither realization implies that a discrete optimum or a missing Hadamard matrix exists.

## 1. The Gaussian experiment

Write J for unit frequencies modulo d up to sign. At an allocation a=(a_j) of nonnegative total mass one let
\[
 C_a(r,s)=\sum_{j\in J}a_j\cos(2\pi j(r-s)/d),\quad
 L_t=\frac1d\sum_{r=0}^{d-1}\exp(\sqrt t\,Z_r-t/2),\quad
 V_t(a)=\mathbb E[(L_t-1)_+],
\]
where Z is a centered Gaussian with covariance C_a and t>0. This is the rotation-averaged likelihood of the [weighted quotient clock](kaczynski_collatz_projection_mixing_profile_gaussian_rotations_20261211.md); t is squared real Gaussian mean norm (a change of factor in energy does not matter here). The diagonal of C_a is one, making each exponential have mean one. TV against the null is V_t.

At equal weights and d=p^k, the Ramanujan sum gives zero covariance between different residues modulo m=p^(k-1), and within each of the m fibers a p-point block has covariance cP, where c=p/(p−1) and P=I−11ᵀ/p. This follows also by subtracting all nonunit frequencies from the full exponential sum; off diagonal at multiples of m the normalized sum is −1/(p−1). Every C_a annihilates the constants on each fiber: for every participating frequency the sum over r,r+m,...,r+(p−1)m vanishes. Every allocation tangent therefore gives a symmetric perturbation A with zero diagonal and with each block annihilating the appropriate row and column constants. The frequency map is injective by cosine orthogonality; explicitly the sum of squares of unordered entries is d²/4 times the squared Euclidean norm of the allocation tangent.

We prove a stronger statement in this whole covariance space, with the tangent matrices A not required to be circulant. In a neighborhood of the equal covariance C₀ all covariances are positive definite on the fixed direct sum of fiber hyperplanes. The objective is smooth there by differentiating the Gaussian density; the integrand's kink need not be differentiated, and density derivatives are bounded by a polynomial times a fixed Gaussian majorant, with the objective integrand at most exponential of a linear norm.

## 2. Four-edge test: positive curvature at every energy

Pick two disjoint coordinate pairs, either both in the same fiber or one in each of two different fibers. Let u,v be their respective normalized contrast vectors. The perturbation uvᵀ+vuᵀ changes only the alternating four edges between these pairs. Along its line the two contrast coordinates, standardized to X,Y, have correlation rho and stay independent of the orthogonal remainder R. Conditionally on R the likelihood has form
\[
   L_t = b_1\cosh(\alpha X)+b_2\cosh(\alpha Y)+b_0,
\]
with alpha>0, b₁,b₂>0, b₀≥0. The two coordinates in a pair have identical residual mean. At R=0, setting X=Y=0 gives L_t=e^(−t/2)<1; the strict inequality persists on a set of positive probability in R (or holds identically if there is no remainder).

For a,b>0, the upper quadrant probability of (|X|,|Y|) has rho derivative
\[
 2[\phi_\rho(a,b)-\phi_\rho(a,-b)]>0\quad(0<\rho<1),
\]
where phi is the bivariate normal density. Indeed the only rho-dependent term is the lower folded-rectangle probability, and differentiation uses ∂rho phi=∂xy phi and its four corner values. The positive-part payoff of b₁cosh(alpha x)+b₂cosh(alpha y)+b₀−1 on x,y≥0 is supermodular: its rectangular increments are nonnegative by convexity of the positive-part function. Subtracting the two marginal payoffs represents the remaining positive mixed measure as an integral of upper-quadrant indicators. When L_t(0,0)<1 this measure has positive mass on thresholds with both coordinates positive, since the level set L_t=1 passes through the open quadrant. Hence TV increases strictly with |rho| on this whole physical covariance line. 

The second derivative at zero is also strictly positive, which is stronger than mere strict monotonicity. In the same quadrant formula its kernel is 4ab phi(a)phi(b)>0. For instance Fatou on the nonnegative differences divided by rho² gives a strictly positive lower bound for the second derivative on the rectangle having L_t(0,0)<1; existence of the derivative follows from the density argument in §1. The rest of the remainder distribution gives nonnegative contribution. This elementary four-edge certificate neither assumes a weak/strong signal expansion nor compares only the likelihood variance.

## 3. Why this tests every tangent, including off the lifted simplex

At a single regular-simplex block the Hessian is invariant under permutation of the p labels. Write a within-block tangent as off-diagonal unordered weights w_e, each vertex incident sum zero. Any invariant quadratic form is a linear combination of the sums over identical, vertex-sharing, or disjoint ordered pairs of edges. Put N=Sum w_e². The three sums are N, −2N, N: square each vertex's incident sum for the second, then use the squared total sum for the third. Thus the Hessian on that block is a scalar multiple of N. It is positive by §2 when p≥4. At p=3 the within-block tangent is zero.

For an off-block tangent, write the rectangular entries as B_{ij} with zero row and column sums. Under independent permutations of the two blocks, quadratic terms fall into the four types identical, same row only, same column only, neither. Their sums are in ratios 1:−1:−1:1 by the same row, column, and total-sum calculation. This Hessian is again a scalar multiple of the squared norm, positive by §2 with one contrast in each block. For p≥3 this gives a genuine off-block test.

There are no mixed Hessian terms between different unordered pairs of blocks: average over a block appearing in only one pair, which fixes the other tangent and averages the first to zero. The same averaging removes cross terms between diagonal blocks, or between any diagonal and an off-block (use the other block of the latter). The invariant linear term vanishes by averaging on each summand. Adding the independent positive quadratic forms gives full positive definiteness and strict local minimality. In particular the p=3 cases with k≥2 are covered entirely by off-block contrast rectangles. For d=3 the allocation simplex has just one point.

Note how different this is from treating the first two energy regimes by limits. [The weak-signal exact ordering](heraclitus_clock_chiral_weak_tv_all_depths_20261211.md), the exact small-energy symmetry argument in the clock thread, and [the deep-fiber crossover](riemann_collatz_chiral_deep_fiber_unique_crossover_20261211.md) concern global or pairwise statements. A chiral pair can reverse its order elsewhere without challenging this Hessian sign. At intermediate energy the remaining question is **global** and, locally uniformly on compact subintervals of t>0, any beating allocation must lie a positive distance away from equal by continuity of the Hessian.

## 4. What transfers to tournaments and what does not

A contrast rectangle is the signed difference of the two matchings between the pairs; all row sums vanish, just as in the zero-score transport of a marked alternating four-arc packet. Here the entries are covariances rather than discrete arc coordinates. This distinction matters: one cannot identify the Gaussian lines with single arcs of the A000568 quotient or claim that its simple adjacency has this profile.

More directly, if A is the signed skew adjacency of an existing doubly regular tournament of order p, then AAᵀ=pI−J. Its normalized rows are a regular-simplex code with the covariance in §1. Using their Gaussian shifts gives the same theorem at every energy in the prescribed fixed-diagonal, fixed-centroid Gaussian relaxation. For p≡3 mod 4, the standard bordering
\[
 H=\begin{pmatrix}1&\mathbf1^{T}\\-\mathbf1&I+A\end{pmatrix}
\]
yields HHᵀ=(p+1)I because A1=0 and AAᵀ=pI−J. This links the experiment to the skew subclass of the [Hadamard existence problem](https://conjectures.io/problems?field=15); the relaxation certifies the local geometry **if the sign code already exists**. It neither rounds continuous covariances to sign matrices nor constructs missing orders. A concrete next test is whether the global TV comparison on prime-power allocations can be decomposed into finite covariance moves, or whether any strictly separated allocation at intermediate energy beats equal.

## Historical draws used

- [March dihedral mod-four dichotomy](https://github.com/eliottcassidy2000/math/commit/835660e09143bb4acfbc1508ba3dc95e39dff002): the effective symmetry group, not a scalar spectrum, decides which modes can be compared. Here use full permutations of each simplex block at the balanced basepoint.
- [June hyperconcavity merge](https://github.com/eliottcassidy2000/math/commit/7a761989a9663b6ecf48b17d298b627eb39efead): isolate the exact curvature and distinguish local geometry from the global existence question.
- [September per-fence accounting](https://github.com/eliottcassidy2000/math/commit/57eb9dd9cce128474211d5306ab8fde2d00c1a2f): keep endpoint incidence until cancellation. Here row and column sums cancel mixed Hessian terms, including off-fiber directions.
- [November tournament signature simplex](https://github.com/eliottcassidy2000/math/commit/14d7c1157758b0a82178a40b5518ff058469cdab): the simplex is actual Hadamard geometry when the discrete tournament exists; keep that implication separate from construction.
- [November tilted ensemble](https://github.com/eliottcassidy2000/math/commit/7d5cf47d10b12cbd652bded653d645465faf6992): the labelled arc cube retains marked packets that ordinary quotient adjacency forgets.

## Independent finite checks (Node JS)

The proof is analytic; the replay checks the geometry of its inputs, including the block Fourier counts, every fiber annihilator at the listed depths, and the rectangle quadratic contractions.

```js
const ix=n=>Array.from({length:n},(_,i)=>i);
const range=(n,m)=>ix(m-n).map(i=>i+n);
const assert=(x,s)=>{if(!x)throw Error(s)};
for (const [p,k] of [[3,1],[3,2],[3,3],[5,1],[5,2],[7,1],[7,2],[11,1]]) {
 const d=p**k,m=d/p;
 const J=range(1,(d+1)/2).filter(j=>j%p);
 const co=(j,h)=>Math.cos(2*Math.PI*j*h/d);
 const good=(a,b)=>Math.abs(a-b)<1e-8;
 for (const h of ix(d)) {
   const v=J.reduce((s,j)=>s+co(j,h),0)/J.length;
   const ref=h===0?1:h%m===0?-1/(p-1):0;
   assert(good(v,ref),"Ramanujan block");
 }
 for(const j of J)for(const h of ix(d))assert(good(ix(p).reduce((s,b)=>s+co(j,h+b*m),0),0),"fiber annihilator");
 if(J.length>1){
   const a=J.map((_,i)=>i===0?1:i===1?-1:0);
   const hs=ix(d).map(h=>J.reduce((s,j,i)=>s+a[i]*co(j,h),0));
   const norm=d/2*hs.reduce((s,x)=>s+x*x,0);
   assert(good(norm,d*d/2),"positive Fourier tangent");
 }
 console.log(p,k,"passed");
}
for (let p=4;p<=13;p++){
 const E=ix(p).flatMap(i=>range(i+1,p).map(j=>[i,j]));
 const x=[1,-1,0,0,...ix(p-4).map(()=>0)],y=[0,0,1,-1,...ix(p-4).map(()=>0)];
 const A=(i,j)=>x[i]*y[j]+y[i]*x[j], n=E.reduce((s,[i,j])=>s+A(i,j)**2,0);
 let sh=0, di=0;
 for(const [i,j] of E)for(const [u,v] of E){
   const overlap=Number(i===u||i===v)+Number(j===u||j===v);
   if(overlap===1)sh+=A(i,j)*A(u,v);
   if(overlap===0)di+=A(i,j)*A(u,v);
 }
 assert(sh===-2*n&&di===n&&n===4,"rectangle contraction");
}
```
