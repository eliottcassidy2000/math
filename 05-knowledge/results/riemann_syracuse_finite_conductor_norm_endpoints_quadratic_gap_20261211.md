# Finite-conductor Syracuse lift: exponential endpoint gaps, quadratic interior gaps

Use the notation and the sharp uniform constants C_p of [the all-p Syracuse lift](https://github.com/eliottcassidy2000/math/blob/383ddf2f83776bebcbcbb2ac823db581d226e804/05-knowledge/results/collatz_syracuse_sharp_all_p_lift_and_fourier_sparsity_20261211.md). Let N=2·3^(k−1), L=N/3, k≥2. The operator K=∑_(a≥1)2^(−a)T^a, T g(j)=g(j−1), acts from rows with g(j+L)=ω^[c(−1)^j]g(j), c=±1, into all rows on the N-clock. Denote its finite-conductor norm by C_p(L).

**Theorem.** At p=1 and infinity the exact norm is
```
C_1(L)=C_∞(L)=(1−2^(−L))/sqrt(1+2^(−L)+2^(−2L)).
```
At p=2 the exact squared norm is
```
C_2(L)^2=5/[17−8 cos(4π/N)].
```
For every fixed 1<p<∞, the deficit C_p^p−C_p(L)^p is bounded above and below by positive p-dependent constants times L^(−2) as L grows. At the endpoints the deficit instead is asymptotic to (3/2)·2^(−L).

## Exact endpoint and midpoint computations

Represent the input by its L freely chosen coordinates; their normalized norm agrees with the N-coordinate twisted norm. In any output coordinate, group shifts according to their residues a0∈{1,…,L}. They hit a fixed input coordinate and all contributions from that class sum as a geometric progression with ratio 2^(−L)ω or its conjugate (possibly an outside unit phase). Thus each row, and each column within any output block of L consecutive coordinates, has absolute entries exactly the multiset {2^(−a0)/|1−2^(−L)ω|}. The normalized L¹ norm is the maximum normalized column sum (attained by a single input coordinate), and L∞ is the maximum row sum (attained by aligning the input phases of that row). This gives both exact endpoint values even though their maximizing inputs differ.

For L², the two terms (2/3)TW and (1/3)T²W are orthogonal over the length-three fibers, where W=(3/4)(1−T²/4)^(−1)g. On each parity of the N-clock the frequencies of T² have angles 2πm/(N/2) with m constrained to one nonzero residue class mod 3 by the twist. The smallest absolute angle is 4π/N, attained on each parity (with opposite signs). The squared amplification is therefore (5/9) times the square of the largest multiplier of W. This gives the stated fraction, attained by a plane wave on a single parity.

## Interior upper bound for the finite-conductor norm

Let V(z)=|z|^(p/2−1)z, with V(0)=0. For any fixed 0<t<1 the Jensen deficit
```
t|x|^p+(1−t)|y|^p−|tx+(1−t)y|^p
```
is at least c_(p,t)|V(x)−V(y)|². To see this, normalize |x|+|y|=1 and use strict convexity and compactness off the diagonal. Near the diagonal both are bounded away from zero; the Hessian of |z|^p is positive definite there, and V is locally Lipschitz, giving the same bound. Group just the first two weights 3/4,3/16 in the positive resolvent W and apply ordinary Jensen to the rest. After averaging the result yields
```
||g||_p^p−||W||_p^p ≥ c_p ||V(g)−T²V(g)||_2².
```
V phase-equivariantly retains the same twist. The parity frequency calculation just made gives ||V(g)−T²V(g)||_2² ≥ 4 sin²(2π/N)||V(g)||_2². Thus the all-p fiber bound ||Kg||_p ≤ C_p||W||_p saves a fixed p-dependent fraction of order L^(−2).

## Matching lower bound: smooth the twisted seam

Choose a nonnegative nonzero smooth bump f on [0,1] with support in (1/4,3/4) and |f'|²≤Bf, for example the square of a smooth bump. In the free block use g(j)=s_j f(j/L), with the parity pair s equal to (1,0), (1,−1), or (1,1) in the regimes 1<p<2, 2≤p<4, or 4≤p<∞ respectively. Extend by the exact twist. These are the same optimal constant parity choices as in the uniform computation, now with a slowly varying common envelope.

For j=bL+q with 0≤q<L and x=q/L, the shifted contributions give
```
Kg(j)=α_(b,j mod 2) f(x)+β_(b,j mod 2) f'(x)/L+O(L^(−2)).
```
Here α sums the constant parity/twist factors with weights 2^(−a), and β sums the same factors with weights −a 2^(−a). Taylor's theorem and the finite second moment of a justify the expansion; any shift reaching other blocks with a nonzero envelope requires a≥L/4 and has exponentially small contribution. For all six parity/block combinations α is nonzero: the two mode weights are 2/3 and 1/3, or just one of these in the one-parity test.

For fixed α≠0 and β, the p-th power of the modulus of this expansion is
```
|α|^p f(x)^p + p|α|^(p−2)Re(conj(α)β) f(x)^(p−1)f'(x)/L + O(L^(−2))
```
uniformly. If |f'|/L is small relative to f, the Hessian remainder is bounded by a constant times f^(p−2)|f'|²/L². If it isn't, |f'|²≤Bf implies f=O(L^(−2)) and all terms are O(L^(−2p)); the additive O(L^(−2)) in Kg also contributes only O(L^(−2)) after taking the p-th power, by boundedness and local Lipschitz continuity.

Each parity's normalized sample mean of f^p is its integral plus O(L^(−2)) by the periodic trapezoid estimate (its derivative is Lipschitz). The sample mean of f^(p−1)f' is O(L^(−1)) since the function is Lipschitz and has integral zero. Thus the first-order term cancels on each parity separately. The leading constants given by the optimal parity pairs yield the ratio C_p^p+O(L^(−2)), as claimed. The smooth envelope changes the finite-size loss, not the phase switch of the uniform model.

The endpoint and L² test vectors were checked at six conductors from L=2 through 486. A separate squared-sine envelope replay at six interior exponents and four lengths verifies the L^(−2) scale numerically. These are operator statements on arbitrary input rows; no claim is made about the actual Syracuse Fourier row following these envelope tests or about Collatz convergence.
