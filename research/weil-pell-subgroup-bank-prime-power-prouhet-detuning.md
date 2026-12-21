# A diffuse cosine makes the subgroup optimum strict, but digit sums make the gap tiny

Take the [uniform-subgroup exact phase benchmark](https://github.com/eliottcassidy2000/math/blob/9ab16c85f56136f6e8808c171de94c50eb757034/research/heraclitus-erdos367-pell-subgroup-phase-exact-minimax.md) with a prime q. Instead of Haar background put
```
λ=α U_q+(1−α)(1+ε cos(2πx)) dx,     0<α<1, 0<ε≤1.
```
Use the same limiting Pell kernel P and at most M arms of total mass one. For M=q^m and m≥1, the best error K_M satisfies
```
α E_(qM)(0) < K_M ≤ α E_(qM)(0) + exp[−(log M)²/(2 log q) + O_q(log M)] .
```
The strict lower holds also for complex arm weights; the upper uses exactly M positive equal weights. Here E_N(0) is the [single-atom exact error](https://github.com/eliottcassidy2000/math/blob/b3e1492be5b7e3fab3f2c623ea63c2e248771a16/research/heraclitus-erdos367-pell-phase-bank-exact-zero-deficit-minimax.md). If gcd(M,q)=1 and M≥2 instead, the uniform M-grid gives **exact equality**, because it kills the cosine and convolves with U_q to the uniform qM-grid.

## Why equality fails at prime-power budgets

It suffices for the lower bound to use real weights, since taking the real part cannot increase the norm. Averaging the full phase profile over H_q=(1/q)Z/Z removes the diffuse cosine while preserving the atomic term. Hence contraction gives the lower bound α E_(qM)(0). Equality would force the atomic profile to be the unique optimal uniform qM-grid profile. As in the subgroup benchmark, the original M arms must therefore be exactly one lift of each of the quotient grid positions, all with weight 1/M. Up to common rotation they have positions
```
t_j=j/(qM)+s_j/q,     0≤j<M,  s_j∈{0,…,q−1}.
```
The atomic profile attains its positive maximum excess at all qM grid nodes. If the full error attains the same bound, its excess cannot be larger there. The cosine averages to zero at the q points in each H_q-orbit, so every value of that diffuse correction at every node must be zero. A nonzero single sinusoid cannot vanish at all qM≥4 nodes. Since P̂(1)≠0, the lift must have μ̂(1)=0.

But ζ_(qM) has degree M over Q(ζ_q): the two cyclotomic degrees have ratio M, and the smaller field is a subfield. A sum of the form Σ_(j=0)^(M−1) ζ_q^(−s_j) ζ_(qM)^(−j) cannot vanish, because it is a nonzero polynomial of degree <M over that field evaluated at a primitive root. This proves nonattainment of equality.

There cannot even be a sequence of real signed M-arm banks tending to equality. The averaged atomic profiles would tend to the sharp peak bound, so the strict Jensen gap comparison in the single-atom proof forces all qM gaps to converge to 1/(qM) (allow zero gaps for padding). Their atomic positions are then uniformly separated. The first qM Fourier moments of the atomic bank are bounded because the corresponding P̂(k) are nonzero and the output profiles are uniformly bounded. The Vandermonde systems on these separated positions bound the atomic weights, and in this regime no two original arms can project to the same H_q-coset. Thus the original real weights are bounded. Extract a convergent subsequence of positions and weights, contradicting the nonattainment argument. The real-part reduction then also rules out a complex sequence approaching equality.

## Digit-sum lifts give the upper bound

Write j in base q with m digits d_a and put s_j=Σ_a d_a mod q. This is a Prouhet-type assignment of the lifts. In the first Fourier coefficient the digit sums factor:
```
M μ̂(1)=∏_(a=0)^(m−1) Σ_(d=0)^(q−1) (ζ_q^(−1) ζ_(qM)^(−q^a))^d .
```
Each factor vanishes if its second root is replaced by 1. Its magnitude is at most C_q q^(a−m), by subtracting that zero sum termwise and using |exp(ix)−1|≤|x|. Multiplying, and dividing by M, gives the displayed superpolynomial upper bound for the diffuse correction. The entire atomic part still equals the exact subgroup optimum. The finite M gap is strict even though the two terms are asymptotically indistinguishable at every fixed polynomial scale.

The [complementary-grid atomless construction](https://github.com/eliottcassidy2000/math/blob/4e073a7fc214dff62fdc86eeebef7abdcf5b0c71/research/hardy-erdos367-atomless-exact-equal-weight-complementary-grids.md) changes grid sizes to detune an arbitrary diffuse law. Here the quotient grid is fixed exactly, and only the lifts change. The [mixed-clock Smith layers](https://github.com/eliottcassidy2000/math/blob/b344c4886a8515ca5e7a2efce974a010ddafe990/research/weil-riesel-mixed-clock-equivariant-smith-layers.md) provide an independent example of the distinction between a quotient clock and its marked lift. The [ternary digit transfer for Cantor detuning](https://github.com/eliottcassidy2000/abstract-structures/blob/6fea9d617f4faace8b90b97bd5cb40d20234b6f7/abstract-concepts/pell-cantor-detuning-ternary-transfer-strict-exponent.md) motivates factoring by one digit at a time. This is a benchmark for the abstract limiting marked kernel; it is not a claim about the unrestricted Erdős product.
