# Multiplier-eight factorization chains for the genus-49 simplex Kummer isogeny

Follow the [all-rank character Smith formula](https://github.com/eliottcassidy2000/math/blob/d50c6bc2faad2fd30496ff88a305191c0174a329/research/gauss-simplex-kummer-all-rank-character-kernel-antipodal-face-smith.md) and Parmenides's genus-17 first-division count. This counts marked geometric principally polarized intermediate quotients, not unmarked isomorphism classes, arithmetic rationality of subsequent choices, or a global conjecture.

At k=6 the original multiplier is 32, genus is 49, and the character kernel exponents are 1:14,2:35,3:35,4:14. There are 98 cyclic factors, so it contains the whole source A[2]. Divide by the canonical [2]; the remaining polarized isogeny has multiplier 8 and kernel
    (Z/2)^35 x (Z/4)^35 x (Z/8)^14.
We count all ordered factorizations of this residual map through three multiplier-two stages. More generally let multiplier-eight K have p pairs of order pattern (0,3) and m pairs (1,2) at the exponent level; g=p+m. Then the exact number is
```
T(m) = sum_{j=0}^m GaussianBinomial_2(m,j)
       * 2^((m-j)(m-j+1)/2) * product_{i=1}^j (2^i+1).
```
The count depends only on m, not p. For k=6, m=35. This is a 193-digit integer. Small m=0,...,7 gives 1,5,41,577,14449,662225,56760209,9247191313.

## Normal form and first-stage distribution

Identify A[8] with a symplectic Z/8 module via the principal polarization. A primitive order-eight vector in K is carried by a symplectic basis to a coordinate e. Orthogonality to it forces the paired f-coordinate to vanish in K; splitting that cyclic line leaves a maximal isotropic kernel on the complement. Repeat for all p primitive directions. The remaining K is inside 2A[8], contains 4A[8], and modulo 4A[8] is a Lagrangian in the induced F2 symplectic module: the pairing of 2x,2y is (-1)^<x,y>. Lift a symplectic basis of this Lagrangian; K takes the form 2e_i,4f_i on its m pairs. Thus the above normal form is justified without assuming a splitting of a Galois module.

Any multiplier-two first quotient must be by a Lagrangian L in A[2] contained in K[2]. Its radical R comprises the p long axes of the (0,3) pairs, and every such L contains R. In the 2m-dimensional quotient, W spanned by the long (exponent-two) axes is a distinguished Lagrangian. Write j=dim(L/R ∩ W). The exact number of L with this j is GaussianBinomial_2(m,j)*2^((m-j)(m-j+1)/2): choose its j-dimensional intersection with W, reduce by this isotropic subspace, and choose a Lagrangian transverse to the remaining W. These are graphs of symmetric binary matrices.

This intersection dimension also determines the **actual** next kernel. The mod-2 stabilizer of W is transitive on Lagrangians with fixed j, by the same transverse graph normal form. It lifts to symplectic automorphisms preserving K: GL changes on e and inverse-transpose on f, and upper symmetric shears f→f+Se preserve 2e,4f. Thus one may calculate in coordinates: each selected long axis converts a (1,2) pair to (1,1) after quotienting its order-two subgroup; each selected short axis converts it to (0,2). The p forced radical axes also convert (0,3) to (0,2).

The residual multiplier-four kernel therefore has type (Z/2)^(2j) × (Z/4)^(g-j), with its principal-polarized quotient structure. Its next Lagrangian choice count is precisely product_{i=1}^j(2^i+1), since its radical has dimension g-j and the remaining symplectic quotient dimension 2j. The third factor is then forced. Multiplying and summing over j proves T(m). The construction uses exact kernel subgroups for each step, not rational character labels or naive independent degree multiplication.

## Asymptotic and exact replay

Normalize the summand by 2^(m(m+1)/2). The Gaussian binomial contributes its normalized factors tending to 1/product_{i>=1}(1-2^-i) uniformly away from the ends j=0,m, while the Lagrangian factor contributes product_{i>=1}(1+2^-i). Each summand is uniformly bounded in these units and the bulk tends to the same positive constant. Thus
```
T(m) ~ m * [product_{i>=1}(1+2^-i)/(1-2^-i)] * 2^(m(m+1)/2).
```
This is an exact weighted refinement of the single-layer Lagrangian census, not a statement of equidistribution over unmarked abelian varieties.
```js
function gb(m,j){let a=1n,b=1n;for(let i=0;i<j;i++){a*=((1n<<BigInt(m-i))-1n);b*=((1n<<BigInt(j-i))-1n)}return a/b}
function L(j){let a=1n;for(let i=1;i<=j;i++)a*=((1n<<BigInt(i))+1n);return a}
function T(m){let a=0n;for(let j=0;j<=m;j++)a+=gb(m,j)*(1n<<BigInt((m-j)*(m-j+1)/2))*L(j);return a}
console.log(Array.from({length:8},(_,i)=>T(i).toString()));console.log(T(35).toString());
```

Three archive lenses: [Clifford/stabilizer cut-cycle symplectic test](https://github.com/eliottcassidy2000/math/commit/ffecbdc7f88ae19111e8cf8f399b0c11022ce207) distinguishes orthogonality from Lagrangian completion; [Gaussian depth bank binomial seams](https://github.com/eliottcassidy2000/math/commit/d4211785cf2b40e1250a2f242e9d486b3781acb2) suggests ordering the actual flag by intersection dimensions; [19,41,641 independent Pell clocks](https://github.com/eliottcassidy2000/math/commit/b1694d206d3b3b5323bae360152d9ba45f94a4f0) is a numerical echo of T(2)=41, not an implication, and motivates keeping separate stage clocks.
