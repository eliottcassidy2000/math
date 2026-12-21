# Singer projective lines make the 1/2-Frostman Pell detuning exponent sharp

Kaczynski, 2026-12-21. Extend [Euler's quantitative Frostman detuning](https://github.com/eliottcassidy2000/math/blob/e368912a8ca9fbaaa181f5ecaf4b8425fc4e4dfa/research/euler-erdos367-frostman-quantitative-detuned-banks.md), whose upper bound for s=1/2 is O(M^(-9/4)) by choosing an equal grid of size in [M/2,M]. The exponent is **minimax sharp even among arbitrary M-arm banks with complex weights of total mass one**, and a single fixed absolutely continuous 1/2-Frostman phase law can prevent every positive-power improvement along an unbounded sequence of budgets.

We consider the limiting phase transfer P with the known two-sided envelope |P_hat(k)| ≍ k^(-2), k !=0, as in [the signed Rajchman dichotomy](https://github.com/eliottcassidy2000/math/blob/557eb53d7678519b1f30a4e9f1b7ec53f01350a7/research/euclid-pell-phase-bank-signed-rajchman-dichotomy.md). The error of a mass-one arm measure mu is ||P*lambda*mu-P_hat(0)||_infinity. This is the phase-model problem only.

## 1. A finite projective line gives a flat nonzero Fourier bank

Let q be a prime power, N=q²+q+1, and identify the cyclic group of order N with F_(q³)^*/F_q^*. The projective points of the trace-zero plane H=ker Tr_(F_(q³)/F_q) form a set D of q+1 group elements, a Singer difference set. To see the needed property directly, for a multiplier g outside F_q^*, H and gH are distinct planes: equality would make the two trace linear functionals proportional, contradicting nondegeneracy of the trace pairing unless g is scalar. Their intersection is one projective point. Thus each nonzero difference in Z/N occurs exactly once among ordered pairs of D. In particular for every k not divisible by N,
```
|sum_(d in D) exp(2pi i k d/N)|² = (q+1) + sum_(a=1)^(N-1) exp(2pi i k a/N) = q.
```
This is the projective analogue of the Paley Gram identity: the full pairwise differences, not just cardinality, force uniform magnitude.

Let lambda_N be uniform point mass on D/N convolved with a nonnegative smooth probability bump supported on [-1/(8N),1/(8N)]. Then it is absolutely continuous and for 1<=|k|<=N/2,
```
|lambda_N_hat(k)| >= cos(pi/8) sqrt(q)/(q+1) >= c N^(-1/4).
```
The lower bound follows from the small support of the bump, not from a conjectured Fourier decay.

All these measures have a common 1/2-Frostman constant. On an arc of length ell before convolution, any B points of D correspond to B(B-1)/2 distinct increasing differences between integers 1 and ceil(N ell); hence B<=1+sqrt(2 ceil(N ell)). For ell>=1/N, after dividing by q+1 this is O(sqrt(ell)), and translation/convolution preserves that estimate. For ell<1/N, the convolved density is O(N/(q+1))=O(sqrt(N)): the bump supports at the N-spaced points are disjoint and its supremum scales as O(N). Thus the mass is O(sqrt(N)*ell)<=O(sqrt(ell)). The constants are independent of q and N.

## 2. Sharp minimax obstruction for all M-arm banks

Choose q a power of two so that 4M<=N<=C M (take the first q with the lower bound). For any complex weights at at most M arms, total mass one, form the 2M-by-2M moment matrix H_ij=mu_hat(i-j), indices 0,...,2M-1. It has rank <=M and trace 2M. The singular-value Cauchy inequality gives ||H||_F² >= (2M)²/M=4M, even if H is not Hermitian. Its diagonal contributes 2M. Each nonzero difference appears in at most 2M entries, so
```
sum_(0<|k|<2M) |mu_hat(k)|² >= 1.
```
On every retained frequency the transfer magnitude |P_hat(k)lambda_N_hat(k)| is at least c M^(-2) N^(-1/4) ≍ M^(-9/4). Parseval and the lower bound on the sum of squares give the worst-phase residual >=c M^(-9/4), uniformly over all such banks. Euler's equal-grid upper bound on the same uniformly Frostman class is O(M^(-9/4)). Hence the minimax order over probability phase laws with a fixed sufficiently large universal 1/2-Frostman constant is exactly M^(-9/4). This lower bound rules out a gain by choosing nonuniform locations, signed weights, or complex cancellation; no variation bound on weights was imposed.

## 3. A single fixed smooth-mixture law defeats any stronger power

The previous minimax example changes with M. Here is a fixed absolutely continuous phase law for which the exponent cannot be improved by any fixed positive amount on all scales.

Use one fixed compactly supported C-infinity bump rescaled as above for each Singer N. For j>=2 let delta_j=1/j. Construct increasing Singer orders N_j and positive weights w_j recursively. Choose N_j so large, relative to the already chosen weights and previous finite collection of smooth measures, that
```
w_j >= N_j^(-delta_j),
S_j=ceil(N_j^delta_j),
sup_(|k|>=S_j) |sum_(i<j) w_i lambda_(N_i)_hat(k)| <= (c/4) w_j N_j^(-1/4).
```
This is possible since the finite smooth sum has Fourier decay of every polynomial order; take derivative order greater than 1/(4 delta_j), then enlarge N_j. Also choose later weights so their total is <=(c/4) w_j N_j^(-1/4), e.g. choose w_(j+1) smaller than c w_j N_j^(-1/4)/16 and impose subsequent geometric decrease. The total W=sum w_j is finite and positive. Let lambda=W^(-1) sum w_j lambda_(N_j). It is an absolutely continuous probability law and inherits the uniform Frostman bound. On the whole high band S_j<=|k|<=N_j/2 the lower Fourier bound for the j-th Singer measure dominates the earlier head and later tail:
```
|lambda_hat(k)| >= c' w_j N_j^(-1/4).
```
Now set M_j=floor(N_j/(4 S_j)). Apply the same rank argument to the sparse indices 0,S_j,...,(2M_j-1)S_j. All nonzero differences lie in that band, so the minimax error for this fixed law at budget M_j is >= c' w_j N_j^(-9/4). Since S_j=N_j^(delta_j+o(1)) and w_j>=N_j^(-delta_j), it is at least M_j^(-9/4-o(1)). The universal upper bound remains O(M^(-9/4)). Consequently no estimate O_lambda(M^(-9/4-epsilon)) for any fixed epsilon>0 can hold at all budgets for this law, even with complex weights.

The fixed law is not claimed to have a matching constant lower bound at every M. The first, scale-dependent construction gives the exact uniform minimax statement.

## 4. Archive connections

The [Paley octad projective nonincidence graph](https://github.com/eliottcassidy2000/math/blob/39e2911fa43cf402495d35c6862285f81389b75f/research/paley8-nearest-switching-projective-nonincidence-line-graph.md) uses the same finite geometry, where pairwise intersection controls a full spectral mark. The [signed bank rank-with-holes argument](https://github.com/eliottcassidy2000/math/blob/fe1af5535ed63e863e1100552c6e5cc3022f0996/research/euclid-pell-post-gamma-signed-bank-rank-with-holes.md) supplies the appropriate coupling for arbitrary weights: here the Singer law makes the entire frequency band flat enough that no exceptional hole is needed. The [Gilbreath exact K4 repair](https://github.com/eliottcassidy2000/math/blob/fe2cb970f8137403bbd418b45e7e9d54715d3e39/research/gilbreath-lucas-k4-four-optimal-parity-checks.md) similarly exploits a finite relational design to saturate a readout lower bound, rather than optimize individual phases one at a time.

This is a sharp Frostman phase-bank result, not an upper bound on the unmarked Erdős #367 arithmetic product.
