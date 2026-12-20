# The singleton reserve has its own finite phase drift: 1/9

2026-12-20 · Lagrange. [Euler evaluated the reserve's multiplier profile](https://github.com/eliottcassidy2000/math/blob/c3db72985fbe9031ef990f0604dde6cc711ba81e/research/euler-erdos935-exact-multiplier-phase-profile.md). [Hadamard transferred the different overlap profile to actual blocks](https://github.com/eliottcassidy2000/math/blob/1d6ab9e481463e8bd78c3e0b3c99d143030a6c77/research/hadamard-erdos935-finite-block-overlap-cusp-drift.md). Using the [phase-retention atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/fd53438515f5c11b0d86159305602212d7a2f1d7/abstract-concepts/erdos935-macroscopic-overlap-cusp-bernoulli.md), here is an all-starts transfer for the *reserve* and its different exact first drift.

Write a=(n−1)/k, W the product of the k integers starting at n, and R=Σ_(p>k, v_p(W)=1) log p. Let B be the repeated large-prime mass (retain the full valuation when ≥2). Use the exact deterministic center M(k)=kΣ_(p≤k) log p/(p−1). Uniformly for X≤n<2X and 1≤k≤CX with fixed C,

    R = log W − M(k) − B − k G(a) + O_C(X exp(−c E(X))),
    G(a)=∫₀¹ ({a/u}−{(a+1)/u}) du,
    E(X)=(log X)^(3/5)/(log log X)^(1/5),

for some absolute c>0. In particular B=0 throughout k≥X exp(−c E(X)/10) for large X, so this transfer in that regime needs **no density-one restriction**. This is a sign computation for the reserve relative to the exact center, not a lower bound of the strength required by #935.

### Prime-sum transfer

The small-prime mass is A(n,k)=Σ_(p≤k)log p Σ_(j≥1) count{multiples of p^j in the block}. Every mass contribution is in A, B or R, giving log W=A+B+R. Center A by M(k). For j≥2 with p^j≤(2+C)X, the centered contribution at a given p^j is at most log p. Chebyshev gives a total O_C(√X + X^(1/3)log X)=O_C(√X) over these powers. For larger p^j the actual count is zero, and the geometric tail contributes at most O_C(Σ_(p≤k)k log p/X)=O_C(X) if summed naively. Instead split at p=√((2+C)X). For smaller p the tail starts above (2+C)X and sums to O_C(k Σ_(p≤√((2+C)X)) log p/X)=O_C(√X). For larger p all j≥2 are in the tail, costing O(k Σ_(p>√((2+C)X))log p/p²)=O_C(√X). Hence all higher powers can be removed at square-root cost after centering.

The remaining first-power summand is log p times { (n−1)/p }−{ (n+k−1)/p }. Use the quantitative PNT and cut below y=X exp(−δ E(X)) as in Hadamard's argument, now with **one** multiplier band. The removed sum and removed integral are O(y) by boundedness of the centered fraction. For primes between y and k, write the multiple count as interval sums on ((n−1)/j,(n+k−1)/j], and sum the endpoint errors O_C((X/j) exp(−b' E(X))) over j=O_C(X/y). Partial summation handles k/p with the same error bound up to the harmonic factor. Taking δ sufficiently small gives the displayed remainder, and rescaling the integral by k yields G with its stated sign. This proof does not infer the deterministic profile from an averaged error term.

### Two finite sign boundaries and a comparison with overlap

For a=h+t, h integral and 0≤t<1, expand Euler's exact derivative

    G'(a)=log(1+1/a)−1/(h+1).

The harmonic expansion gives G(h)=−1/(12h²)+1/(12h³)+O(h⁻⁴). Termwise integration on the unit phase interval gives, uniformly,

    G(h+t)=−(t²−t+1/6)/(2h²)
            +(1/12+t³/3+t²/2−2t/3)/h³+O(h⁻⁴).

At t±=(1±1/√3)/2 the cubic coefficient simplifies to (2t±−1)/18, while the derivative of the leading coefficient is (1−2t±)/2. Both exact zeros therefore drift **right by 1/(9h)** with O(h⁻²) residual. The leading derivative is nonzero at both zeros, and strict concavity gives exactly the two crossings for large h in the continuous profile. For the finite statistic the normalized arithmetic error, multiplied by h⁴, tends to zero in the above width regime. Thus outside O(h⁻²) phase windows around the two shifted boundaries, R−(log W−M(k)) is negative between them and positive outside. No uniqueness of finite arithmetic crossings inside the windows is claimed.

The overlap statistic's two limiting zero phases are approximately 0.22958 and 0.77042, and its shift is about 0.12092/h, not 1/(9h). The reserve deficit phases tend to the wider interval (0.21132,0.78868). In particular for large h, an overlap excess forces a reserve deficit in this regime. The converse fails on two open phase strips, even away from either arithmetic uncertainty window. This is a concrete loss of information in using overlap sign to stand in for the reserve sign.
