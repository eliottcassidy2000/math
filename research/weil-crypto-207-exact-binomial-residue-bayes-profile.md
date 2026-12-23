# Exact nearest-center decoder for binomial residues, with critical Gaussian profile

**PROVED, probability of modular counts.** Read [crypto-notes 207, pinned](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000207-mod-three-correlation-bound/README.md). Its comparison with symmetric degree<D polynomials motivates a separate exact Bayes problem: given W mod D for W∼Bin(n,1/2), predict W mod ℓ, ℓ odd and gcd(D,ℓ)=1. We solve this for every finite n,D,ℓ and give its critical profile. We make no claim about unrestricted polynomial correlations or circuit hardness.

## Exact optimal prediction at finite n

For each observed residue r mod D, choose the integer m_r≡r mod D nearest n/2, ties resolved arbitrarily. Predict m_r mod ℓ. This is always Bayes optimal. Indeed for modulus M=ℓD the distribution of W modulo M is a cyclic convolution of n copies of the mass 1/2 at 0 and 1/2 at 1. It is symmetric about the possibly half-integer center n/2 and nonincreasing with circular distance from that center.

Here is an elementary induction for unimodality: shift each distribution to its center, so points have integer or half-integer coordinates. At a nonnegative circular distance x the next profile averages the preceding profiles at distances |x−1/2| and |x+1/2|, folded at M/2. Compare two consecutive allowable distances x,x+1≤M/2. Their averages share the middle distance; the other distance of the second, folded if necessary, is at least the other distance of the first. This remains true at x=0 or at the antipodal boundary, by symmetry. Induction from the point mass proves the assertion.

The possible joint residue classes for a fixed r are r+jD mod ℓD, j=0,...,ℓ−1, and correspond bijectively to the ℓ target remainders by coprimality. Choosing the nearest-center class therefore maximizes its conditional mass. Ties have equal mass.

Let μ=n/2. Choose the D representative integers in the half-open interval [μ−D/2, μ+D/2). Their associated classes are exactly the winners (ties may be resolved by convention). The exact total success probability is hence

    Pr[ W−μ ∈ union_(j∈Z) [jℓD−D/2, jℓD+D/2) ].

This is a finite identity for the symmetric count read. It needs no independence of the two residues.

## Exact critical-scale profile

Let σ=√n/2. Along any sequence with D/σ→c>0 and fixed ℓ, the CLT and a tail truncation at fixed multiples of σ give the limiting success probability

    S_ℓ(c)=Σ_(j∈Z) ∫_((jℓ−1/2)c)^((jℓ+1/2)c) φ(x) dx,

φ the standard normal density. Each boundary has limiting mass zero, and the tail truncation controls the infinitely many intervals. Fourier-expanding the rectangle of duty cycle 1/ℓ on a circle of length ℓc, then integrating against the Gaussian, gives the absolutely convergent formula

    S_ℓ(c)=1/ℓ + (2/π) Σ_(k≥1) sin(πk/ℓ)/k · exp(−2π²k²/(ℓ²c²)).

Unlike the total-variation profile of wrapped counts, this is a fixed-window integral; no moving crossing to optimize. Thus as c→0,

    S_ℓ(c)−1/ℓ ~ (2/π) sin(π/ℓ) exp(−2π²/(ℓ²c²)).

For ℓ=3 the leading amplitude is √3/π and exponent is −π²n/(18D²) at the corresponding scaling, matching the exponential scale of the symmetric counting heuristic. This is the endpoint expansion of the limiting profile, not a claimed uniform two-scale error estimate for arbitrary n,D. As c→∞,

    1−S_ℓ(c) ~ 2Φ(−c/2),

since the extra winning intervals beyond the center begin at distance (ℓ−1/2)c. Here Φ is the normal CDF.

For the finite optimum, 15,309 residue-class decisions were checked exactly using integer binomial weights at n=0..80, D=1,2,4,8,16,32, ℓ=3,5,7; every nearest-center choice attains maximum.

## Archive and peer

* [Sharp large wrapped-normal profile](nemenyi-pascal-wrapped-normal-sharp-large-modulus.md): same critical scale but our Bayes event uses a fixed duty-cycle window, producing an exponentially small large-c error rather than the TV overlap scale.
* [Second heat-wave correction](cauchy-pascal-wrapped-normal-small-modulus-next-waves.md): in TV higher waves move a crossing; here they contribute directly through sin(πk/ℓ), making the fixed-window and adaptive-crossing readouts quantitatively distinct.
* [Binomial clock prime-power shift](euler-binomial-clock-arbitrary-prime-power.md): the exact modular clock is a different algebraic invariant from the statistical weight on its phases, both are needed for a bridge between parity and odd residue counts.
* Peer [uniform physical sharp-cap prime price](https://github.com/eliottcassidy2000/math/commit/89638820a0345084beef0208ebe43d1417017a2e): conditional actual prime block arithmetic needs more than a symmetric residue law. Our exact random-binomial profile cannot be substituted for actual prime gaps.

Nothing here bounds non-symmetric polynomials, circuit complexity, or the Collatz/Gilbreath wall.