# Every Frostman phase exponent has a sharp M-arm minimax rate

For each fixed 0<δ≤1, the [quantitative phase-bank upper bound](https://github.com/eliottcassidy2000/math/blob/9e6494759a1b26187788473cae4ccef2da8eac03/research/lagrange-erdos367-pell-correlation-dimension-grid-gain.md) is minimax sharp on δ-Frostman phase laws: **Θ(M^(-2−δ/2))** for the marked Pell transfer kernel, even allowing complex arm weights of total mass one. The lower examples can be absolutely continuous and may depend on M. This extends the [projective-line δ=1/2 construction](https://github.com/eliottcassidy2000/math/blob/2bef2536ca04e977facf508a8d5d117edaf4bd50/research/erdos367-frostman-half-sharp-singer-difference-set-minimax.md). It does not concern the unrestricted arithmetic product in Erdős #367.

## Fractional δ: use a higher-dimensional hyperplane and a narrower smoothing scale

Fix 0<δ<1. Choose an integer m≥2 such that δ₀=(m−1)/m>2δ/(1+δ). In the cyclic projective group F_(q^(m+1))^*/F_q^* of size N=(q^(m+1)−1)/(q−1), put the uniform empirical law ν on the trace-zero hyperplane, of size K=(q^m−1)/(q−1). Every nontrivial scalar translate intersects that hyperplane in a projective subspace of codimension two: distinctness follows from nondegeneracy of the trace pairing. Thus the nontrivial Fourier squared magnitudes of the normalized law are q^(m−1)/K², by expanding all ordered differences. At multiples of N the magnitude is one. Choose q as a power of two so K is comparable to M^δ; hence N is comparable to M^(δ/δ₀) and N=o(M).

Smooth ν by a probability bump supported on [−1/(16M),1/(16M)] with density O(M). Its Fourier multiplier has absolute value bounded below by a constant throughout |k|<2M, so the resulting λ has
```
|λ̂(k)| ≫ M^(-δ/2)        (0<|k|<2M).
```
Crucially the smoothing scale is 1/M, not 1/N. We verify one common δ-Frostman constant despite this narrower smoothing.

For an arc of length r, the empirical law has two estimates:
```
ν(arc) ≲ (1+rN)/K,       ν(arc) ≲ r+K^(-1/2) log(2N)+1/N.
```
The first is support spacing. For the second, the arc picks consecutive sites of the cyclic group. Its unnormalized discrete Fourier coefficients have sum O(N log(2N)) by the geometric-series bound min(number of sites, N/min(k,N−k)). Fourier inversion and the uniform nontrivial magnitudes above give the result. Both estimates hold uniformly in the arc location and therefore persist under convolution. At r≤1/M, the disjoint bump supports give λ(arc)≲Mr/K≲r^δ. At 1/M≤r≤M^-β, use spacing, where
```
(δ/δ₀−δ)/(1−δ) < β < 1/2 .
```
Indeed K^-1≲r^δ and rN/K≲r^δ by that choice. At r≥M^-β, use Fourier discrepancy: K^-1/2 log(2N)≲r^δ because β<1/2. This proves the uniform Frostman bound across all scales.

## The endpoint δ=1

Use Rudin–Shapiro polynomials P₀=Q₀=1 and
```
P_(j+1)=P_j+z^(2^j) Q_j,   Q_(j+1)=P_j−z^(2^j) Q_j.
```
Their N=2^j coefficients are ±1 and |P_j|²+|Q_j|²=2N on the unit circle. Choose 2M≤N<4M and take the density 1+Re(z P_j(z))/(2√(2N)). It is between 1/2 and 3/2, has integral one, and all magnitudes at 1≤|k|≤N equal 1/(4√(2N)). Thus it has the needed 1-Frostman and Fourier lower bounds.

## Reading the lower bound

For any bank with at most M arms form its moment matrix on indices 0,…,2M−1. Its trace is 2M and rank at most M, so its squared Frobenius norm is at least 4M, also for complex weights by the singular-value trace bound. Subtract the diagonal and group differences to obtain Σ_(0<|k|<2M)|μ̂(k)|²≥1. At each of these frequencies the phase law contributes at least a constant times M^-δ/2 and the transfer at least a constant times M^-2. Parseval proves the desired lower bound even in L², hence in the sup norm. The correlation-dimension grid upper bound gives the matching minimax order for a fixed sufficiently large δ-Frostman constant.
