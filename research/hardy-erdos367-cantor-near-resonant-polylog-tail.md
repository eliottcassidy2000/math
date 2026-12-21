# The near-resonant Cantor tail is only polylogarithmic

[Erdős's fixed even-moment law](https://github.com/eliottcassidy2000/math/blob/84998392cae6bc5578793045905fcb9406b8f959/research/erdos367-cantor-all-even-grid-detuning-moments.md) gives exact power exponents at each fixed moment. A different consequence of the same ternary tree controls the extreme tail uniformly in the depth, without taking a limit of unspecified moment constants.

In the marked phase model let E_K be the supremum norm of the uniform K-grid residual, where the kernel has 0<c≤|P̂(k)|k²≤C for k≥1. Let M=3^J and 2≤W≤M/8. For every fixed ε>0, the number of 1≤t≤W with E_(M−t)≥ε M⁻² is O_ε((1+log W)^r) for some finite integer r depending on ε and the kernel. Conversely, for every fixed r≥1 there is an ε_r>0 for which the same count is Ω_r((log W)^r). Constants are independent of J and W. This is a tail statement for marked uniform grids, not for the unrestricted Erdős #367 product.

## Upper bound by counting nonpreferred digits

Put L=ceil(log₃ W), q=√3/2. In the inverse ternary tree of x↦3x mod 1, among three children at most one has |cos(2πx)|>q. Mark that child preferred, and if none exceeds q, mark any one preferred. Every path whose product of cosine magnitudes is at least δ then uses at most R=floor(log δ/log q) nonpreferred branches for 0<δ≤1. There are at most Σ_(a≤R) 2^a binom(L,a) such residues modulo 3^L. For any fixed harmonic k, strip its powers of three from the full Cantor Fourier product and permute residues by the remaining unit. Since L≤J, the first L factors at k(M−t) have the same magnitudes as at the unit times t. This proves the same uniform count for each harmonic's full Fourier coefficient.

Indeed M²E_(M−t)≤B Σ_(k≥1) k⁻²|λ̂(k(M−t))| for a constant B from the kernel. Truncate at a fixed K_ε so that B Σ_(k>K_ε)k⁻²<ε/2. If the threshold is reached, some surviving harmonic has magnitude at least δ=ε/(2B Σ_(k≥1)k⁻²). Apply the preceding count to each of the finitely many harmonics. The conclusion for δ>1 is automatic.

## Lower bound from separated unit digits

Take t with exactly r ternary digits 1, all in positions 0,…,floor(log₃ W)−2 with pairwise gaps at least two. This gives Θ_r((log W)^r) distinct offsets ≤W. At each inverse digit step the fractional state is y=(digit+x)/3. For a 1 step the preceding state is at most 1/6 (because of the previous zero, or x=0 at the start), so y∈[1/3,7/18] and |cos(2πy)|≥1/2. For the succeeding run of zeros, start with x≤1/2 and multiply |cos(2πx/3^j)| for as many j≥1 as the run lasts; this is at least b=∏_(j≥1) cos(π/3^j)>0. The unending leading zeros count as one such run. Hence |λ̂(t)|≥(b/2)^r. For M−t the factors through J agree in magnitude with t, and at (M−t)/M∈[7/8,1] its tail has uniform positive product. The first grid Fourier coefficient gives the claimed lower bound for some ε_r.

Thus resonances at a fixed fraction of the quadratic error occur at most polylogarithmically often; no single power of log controls them uniformly as the threshold is lowered. Finding the sharp logarithmic exponent at a specified threshold remains open here.
