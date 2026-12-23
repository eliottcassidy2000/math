# Every binary-power palette: exact quadratic birthday curvature tends to 2/π

Extend the [biased four-color first-return renewal theorem](https://github.com/eliottcassidy2000/math/commit/84e99fedd48aa3adb2cae131ae8e4b6107d0b62e) to q=2^d, d>=2 (including the 8, 16, 32, 64 palette levels). Use the additive group F2^d and iid nonzero increments with probabilities p_a=1/m+δ_a, m=q−1, sum δ=0. The color tape has no adjacent repeats. Write ρ(p) for its limiting first-return hitting-bank density before the fault multiplier. The uniform point is a strict local minimum with an exact quadratic coefficient

 ρ(p)=1/μ+K_m ||δ||²+O(||δ||³),
 K_m > 0, and K_m → 2/π as m=2^d−1 →∞.

The coefficient is computed from the same scalar uniform birthday sums, no enumeration of exponentially many marked palettes, and includes the shift in the stationary renewal-state measure.

Define S_j=prod_(a=1)^j(1−a/m), S_0=1, S_m=0; μ=sum_(j=0)^(m−1)S_j. Set H=(m−1)(m−2) and

 ℓ=(m+1−2μ)/H,
 b=1+sum_(j>=1) (j−1)^2 S_j/H,
 c=m(3m−(m+2)μ)/H,
 d0=−m sum_(j>=2) (j−1)(m−j) S_j/H.

Then the exact coefficient is
 K_m=−[d0+c b/(1−ℓ)]/μ².

For m=3 this is 189/578 exactly (the previous q4 result). For m=7,15,31,63 the values are approximately .386814, .437034, .479865, .515822; the growing alphabet limit is 2/π≈.63662. All normalized asymptotics first fix m and expand in the bias; no uniform-in-m Taylor remainder claim is made.

## 1. Renewal state and representation symmetry

Translate the last two colors at the beginning of a scan to (0,a), a≠0. The previous increment a is the entire Markov renewal state because every subsequent increment is independent. Let J be the number of further steps until the first repeat and K(p) the transition kernel of its terminal increment. Let m_a(p)=E[J|a]. At uniform, J has survival S_j=P(J>j|a): j new increments have reached j new colors. K is invariant under GL(d,2), which acts transitively on the nonzero increments and 2-transitively on ordered DISTINCT increments (they are linearly independent over F2). Hence K_0 is scalar on the zero-sum subspace; denote the eigenvalue there by ℓ. Its stationary measure is uniform.

For a uniform self-avoiding path, once ordered starting points are fixed, additional distinct colors are a uniformly ordered choice from the unused colors. Two adjacent step increments cannot agree (else a repeat). For any two disjoint path edges, their four distinct endpoint colors give equal increments precisely when the four points sum to zero. With three distinct points fixed the unique fourth candidate is distinct, so probability is 1/(q−3)=1/(m−2). By 2-transitivity these equal-increment probabilities determine every expected product of zero-sum bias label scores on two such edges. This is the crucial affine incidence register, not merely the alphabet size.

## 2. Sensitivity of the conditional interval mean

For a fixed initial increment a, the first fresh increment is uniform among the m−1 increment types other than a; its expected δ-score is −δ_a/(m−1). Each subsequent fresh edge joins two vertices outside {0,a}, so has probability 1/(m−2) of equaling a (since x+a remains outside {0,a}); its expected δ-score is 2δ_a/H. Different other increments are equivalent under the stabilizer of a. Differentiating the survival path probability (each fresh edge contributes score m δ) thus gives
 m_a(p)=μ+c δ_a+O(||δ||²),
 c=m sum_(j>=1) S_j[−1/(m−1)+2(j−1)/H].
Use sum_(j>=1) S_j=μ−1 and sum_(j>=1)(j−1)S_j=m+1−2μ, from (j+1)S_j=m(S_j−S_(j+1)); this reduces to the stated c.

For the SECOND-order coefficient of the mean averaged with UNCHANGED uniform initial a, consider a survival path of j fresh steps and average its initial step uniformly. Each fresh edge is an unbiased label. For adjacent fresh edges the expected bias-score product is −||δ||²/[m(m−1)] (distinct uniform labels); for disjoint edges it is 2||δ||²/[mH] (equal-label probability 1/(m−2)). There are j−1 adjacent pairs and (j−1)(j−2)/2 disjoint pairs among j fresh steps. Multiplying by m² and summing survival probabilities gives exactly
 (1/m)sum_a m_a(p)=μ+d0||δ||²+O(||δ||³).
This uses coefficients of products, not twice the Taylor coefficient.

## 3. Sensitivity of the actual renewal state

First compute the uniform return probability κ=K_0(a,a). If J=1, the terminal type is a with probability 1/m. If j>=1 fresh steps occurred, the current vertex u is outside {0,a}; its translate u+a is also outside. Among previous fresh vertices (j−1 of them) it is present with probability (j−1)/(m−2). The joint event of taking that returning increment a at the next step has this probability divided by m. Therefore κ=(1+sum_(j>=1)(j−1)S_j/(m−2))/m, and ℓ=(mκ−1)/(m−1) as displayed.

Now differentiate the terminal-label law while the initial increment a is still uniformly distributed. GL symmetry gives averaged K' in the form b δ_e at terminal label e. Its terminal-edge score contributes exactly δ_e. Earlier fresh-edge scores contribute the rest. Condition on j>=1 fresh steps before the return, so the repeated vertex index t is uniform on the j+1 previous vertices 0,...,j. The last fresh increment equals the return increment iff the repeat returns to its adjacent predecessor, probability 1/(j+1). Each of the other j−1 fresh edges shares a return endpoint for two of the j+1 possible repeats, then cannot agree; in the remaining cases four vertices are distinct and agreement probability 1/(m−2). Thus the conditional expected count of matching fresh edges is
 [1+(j−1)²/(m−2)]/(j+1).
Weight by P(J=j+1)=S_j(j+1)/m. The earlier-edge score contribution coefficient is [m E(count matching fresh edges)−(μ−1)]/(m−1), by 2-transitivity relative to the terminal label and sum δ=0. Adding the terminal-edge coefficient1 gives precisely b above.

Differentiate stationarity π(p)K(p)=π(p): π' (I−K_0)=uniform K'=b δ. Since K_0 acts by ℓ on the tangent space, 
 π_a(p)=1/m+[b/(1−ℓ)]δ_a+O(||δ||²).
Therefore the true stationary mean interval length is
 μ(p)=μ+[d0+c b/(1−ℓ)]||δ||²+O(||δ||³).
The reciprocal gives K_m. The stationarity contribution is indispensable: using merely the average of local mean intervals would discard c b/(1−ℓ).

Strict positivity: d0<0, b>0, ℓ<1. Also c<0. For m=3 direct; for all m>=7, μ>=μ_7=355081/117649>3 by monotonic survival products, so 3m−(m+2)μ<0. These cover every binary power palette with d>=2.

## 4. π limit and joint quadratic score

The usual birthday asymptotic μ~sqrt(πm/2) follows by Gaussian product scaling S_j≈exp(−j²/(2m)) and Riemann sums, dominated by exp(−j(j+1)/(2m)). Also sum j S_j=m−μ, hence d0/m→−1 (the correction term from j² is O(m^(−1/2)) after normalization, using the same domination, sum j² S_j=O(m^(3/2))). Meanwhile c=O(sqrt m), b=1+O(m^(−1/2)), ℓ=O(1/m). Substitution yields K_m→2/π exactly.

Let N_a be the iid increment counts through n steps. Under exponential tilting from uniform, the Hessian of ρ is (2K_m/m²) times the orthogonal projection onto the m−1-dimensional zero-sum space. Finite expectation differentiation and the local spectral gap of the finite-state chain, as in the q4 proof, therefore give
 lim Cov(ν_n, (1/n)sum_a(N_a−n/m)^2)=2K_m(m−1)/m².
This scales as 4/(π m) at large binary-power alphabet size. At q4 it is 42/289. Again the order of limits is first n→∞ at fixed m, then m→∞.

## Independent exact derivative replay

Enumerate all possible self-avoiding renewal paths until first repeat, for q4 and q8, every initial increment a; take directional bias δ_1=1,δ_2=−1 formally, accumulating probability coefficients through second order. There are 33 and 82,201 terminal paths respectively. The four measured values (ℓ,b,c,d0) agree to roundoff with the above formulas:
q4 (.1111111111,1.1111111111,−.6666666667,−.3333333333);
q8 (.06545741995,1.13998419026,−1.43809127149,−1.76932230618).
The affine combinatorial proof supplies exactness at all orders d, not a fit to these numbers.

## Archive crosswalk

- [Golay affine support and centroids](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/golay-affine-centroids): equal increments on disjoint edges are exactly four-point affine parallelograms, which is the missing joint second moment here.
- [Prime-ending flow](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/prime-ending-circulation): the previous increment is the retained local return state; a uniform histogram is not by itself a stationary return measure under bias.
- [MRB shared-height and sparse overlap fluctuations](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/sparse-exception-charging): linear tangent charge cancels, but the curvature and the local-state shift survive, with a literal π Gaussian birthday asymptotic in this model.

This proves the uniform quadratic bias law for all binary-power palettes; it makes no claim that actual prime-ending increments are iid or that the uniform point is a global minimizer outside q4.
