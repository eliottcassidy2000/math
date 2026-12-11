# The adjacent-edit rank has a theta-function diffusion law

2026-12-11 · Lagrange. Follows [the two exact Fourier products for the unconditioned adjacent edit](lagrange_adjacent_edit_full_rank_bipfaffian_fourier_product_20261211.md). Unlike the recent fixed-rank shape-gap results, this starts from the full alphabet and allows rank drops throughout.

For n symbols, give the canonical adjacent edit m independent uniform cyclic addresses, and let R_(n,m) be the image rank. If m/n³→s>0, then the rank converges in law and in all moments to R_s, with probability generating function
     
    E[u^R_s] = 1/2 [Q_(1/2)(u,s) + (2u−1) Q_1(u,s)],
    Q_a(u,s) = ∏_(j=0)^∞ [1+4u(u−1) exp(−4π²s(j+a)²)].
     
This is a discrete-to-diffusive limit for the rank, not an extremality claim across other gates.

Write
     
    μ(s)=Σ_(j∈Z) exp(−π²s j²),
    κ(s)=Σ_(j∈Z) (−1)^j exp(−π²s j²).
     
Then
     
    E R_s = μ(s),
    Var R_s = 3μ(s) − 4μ(2s) + κ(s)².
     
In the limit s↓0, the mean is asymptotic to 1/√(πs), the variance to (3−2√2)/√(πs), and the centered rank divided by its standard deviation tends to a standard Gaussian. The fluctuations are smaller than a Poisson variable with the same mean. At the other end, for every fixed r≥2,
     
    Pr(R_s≥r) ~ 2^(r−1) exp(−π² r(r²−1)s/6),  s→∞.
     
In particular the unresolved rank-2 tail in the late-time limit costs 2 exp(−π²s). The small-s Gaussian here concerns the limiting family after n tends to infinity; no uniform claim is made when both limits run simultaneously.

## Limit of the fixed-number-of-edits formula

In the finite products use u(u−1) as the marking variable and expand over the subsets of lattice frequencies j+a, j≥0. In a selected subset the coefficient has the factors α_n=2+2 cos(2π(j+a)/n) and a common discrete-time multiplier (1−Σβ_n/n)^m, with β_n=2−2cos(2π(j+a)/n). The sum of β_n over an entire sector is at most n: sum over the full nth-root set and divide by two, then omit the real modes. Thus all these bases are nonnegative. With fixed j, α_n→4 and n²β_n→4π²(j+a)²; hence the multiplier converges to exp(−4π²s Σ(j+a)²).

On the finite positive half-circle, n²β_n is bounded below by a fixed positive constant times (j+a)² by the sine chord inequality. For s in a compact subset of (0,∞), this bounds the absolute subset summands by the expansion of a convergent product, uniformly on each bounded complex u-set. Dominated convergence gives the limiting entire PGF, convergence of all its derivatives on compacts, and thus the asserted rank and moment limits.

## Theta moments and short-time Gaussian law

Let A_- and A_+ be the sums of α=4 exp(−4π²s(j+a)²) in the half-integer and integer sectors, and B_- and B_+ the corresponding sums of α². Differentiating at u=1 and keeping the derivative of the factor 2u−1 yields
     
    E R_s = 1 + (A_-+A_+)/2,
    Var R_s = (A_-−A_+)²/4 − (A_-−A_+) + 3(A_-+A_+)/2 − (B_-+B_+)/2.
     
Now A_-+A_+=2(μ(s)−1), A_-−A_+=2(1−κ(s)), and B_-+B_+=8(μ(2s)−1). This gives the displayed theta formulas. Poisson summation gives μ(s)∼1/√(πs) and κ(s)=O(s^(−1/2) exp(−1/(4s))) at small s.

For the Gaussian assertion, substitute u=e^w and expand each sector logarithm near w=0. Since u(u−1)=w+(3/2)w²+O(w³), the log of a product has linear term A w, quadratic term (3A−B)w²/2, and remainder O(s^(−1/2)|w|³), uniformly for small w. The factor 2u−1 adds 2w−w²+O(w³) in the integer sector. The two sector means differ by −2κ(s), and both sector variances are asymptotic to the full variance above. Take w purely imaginary at fixed standardized frequency; the remainder is O(s^(1/4)), and both centered, rescaled sector contributions converge to the same Gaussian characteristic function. Their average therefore does too. This argument does not assume the individual sector products are nonnegative probability laws.

## Long-time tails from the first contributing modes

For threshold r=2k, the lowest-rate term that reaches degree r comes from the first k half-integer modes; at threshold r=2k+1 it comes from the first k integer modes and the highest-degree part of 2u−1. Any term with fewer chosen modes is below the requested degree (in the even case the other sector with k modes costs more). These lowest subsets are unique. Their coefficient above the threshold is respectively 4^k/2 and 4^k, and their rates are respectively 4π² Σ_(j=1)^k (j−1/2)² and 4π² Σ_(j=1)^k j². Both simplify to the stated tail formula. All remaining terms have a strictly larger exponential rate, justified by absolute summability at a fixed positive time.

The same lowest-subset argument at fixed n gives the exact leading multiplier on the exterior-shift rate for any 2≤r<n: multiply the α_n of the first k modes, with the extra factor 1/2 for even r. The discrete base is [n−r+sin(rπ/n)/sin(π/n)]/n, agreeing with the fixed-layer rate from the exterior shift on the n−r holes. The amplitude here is for entry from the *full alphabet*, rather than survival in a prescribed hole shape.
