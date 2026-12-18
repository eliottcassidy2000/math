# The Mersenne histogram mixing window for any fixed number of blocks

Fix R≥2. Choose a binary word of length RL with exactly w ones, reduce modulo q=2^L−1, and write Δ=w−RL/2. The [two-block sharp window](https://github.com/eliottcassidy2000/math/blob/12d384c6bebaa796b314dd7f91a2bd40bef2ed37/research/hardy-littlewood-two-block-mersenne-sharp-histogram-window.md) extends to every fixed R:
```
TV → 0 iff |Δ| = o(L^(1−1/(2R))).
If Δ/L^(1−1/(2R)) → c, then χ² → exp(C_R c^(2R))−1,
C_R = (2/R)^(2R) · 2(2/π)^(2R) (1−2^(−2R))ζ(2R).
```
For c≠0 total variation stays bounded away from zero, and above this window it tends to one. The constant is 1/3 for R=2 and 128/10935 for R=3. The lower bounds in TV for general R are the rotation estimate from the linked result. What is new is the matching upper window and its collision constant at every fixed R.

## The leading eigenvalue from carry parity

Let p=w/(RL), δ=p−1/2. Before conditioning on weights, let the bits in both words be Bernoulli(p). Denote by D_j the distribution of the difference of two column sums (independent Bin(R,p)). The transfer matrix for collisions has entries D_(2t−s) on states s,t=−R+1,…,R−1. Extreme carries ±R correspond to constant extreme digits in the pair and cannot have equal weights. Each row sum is exactly
```
(1 + (4δ²)^R (−1)^s)/2,
```
because t integral requires the difference to have parity s. The state truncation does not delete any nonzero transition from these rows. At δ=0 the transfer is one half of a primitive Markov matrix. From each state one can move toward zero, and from zero one can reach any positive t≤R−1 successively from t−1 using difference t+1 (and symmetrically on the negative side); zero has a self-loop.

Write π_δ for the normalized left Perron vector and λ_δ for the eigenvalue. Multiplying the row-sum identity by π_δ gives
```
2λ_δ = 1+(4δ²)^R Σ_s π_δ(s)(−1)^s.
```
It remains to identify the stationary parity expectation at δ=0. Let f_R be the density of the sum of R independent uniforms on [0,1] minus another independent such sum. Splitting each uniform into its fair leading bit and half another uniform yields
```
f_R(t)=2 Σ_s f_R(s) D_(2t−s)    at integer t and δ=0.
```
More precisely the continuous refinement sums over the integer difference labels and gives this expression after changing variables at integer t. The integer samples sum to one, because the sum/difference is uniform modulo one and its periodized continuous density is constant. They vanish at the extreme integers ±R. Thus π₀(s)=f_R(s). Poisson summation at the half-frequency, justified by the integrable, summable Fourier transform of this compact convolution density, yields
```
Σ_s (−1)^s f_R(s) = Σ_(j in Z) (sin(π(j+1/2))/(π(j+1/2)))^(2R)
                   = 2(2/π)^(2R) (1−2^(−2R))ζ(2R).
```
The matrix entries are even analytic functions of δ near zero, since D is unchanged by p↔1−p. Therefore log(2λ_δ) is the parity constant times (4δ²)^R, with error O_R(δ^(2R+2)).

## Conditioning on the two exact histograms

Retain the two column weights as coefficient variables. The central log-Perron Hessian in their log variables is diag(R/4,R/4). For each marginal, an unrestricted second word has the same number of representatives for every nonzero residue, and one extra at zero (the word interval has length 2^(RL)≡1 mod q). Its count is within a factor 1+O_R(2^(−(R−1)L)) of the common count. Taking L-th roots gives the ordinary Bernoulli marginal curvature R/4. For the cross term, tilt both Bernoulli parameters together. The normalization contributes exactly the sum of these marginal curvatures, and the term log(2λ_δ)=O_R(δ^(2R)) contributes no quadratic, so the cross curvature is zero.

By simultaneous tilt and exchange symmetry, each log-gradient at parameter p differs from Rp by O_R(δ^(2R−1)). Hence throughout the critical window its normalized effect √L·δ^(2R−1) tends to zero. As in the two-block proof, the zero-state self-loop has labels (0,0),(1,1), and the state-one self-loop has label (1,0), giving the unique maximal torus point. The Gaussian coefficient as L→∞ is therefore (1+o(1))·2 λ_δ^L/(πRL). The same prefactor 2/(πRL) comes from the square of the one-word probability of weight w by Stirling. Dividing and multiplying by q gives 1+χ²=(1+o(1))(2λ_δ)^L, so the displayed constant follows on substituting δ=Δ/(RL). The rotation statistic in the linked two-block paper works for every fixed R and yields nonmixing at nonzero critical bias and TV→1 above it.

A fixed suffix is an invertible transport modulo q and preserves these conclusions. They refer to the entire integer histogram fiber, not to its subset of actual primes.
