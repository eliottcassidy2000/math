# Discrete capped holes: parity correction and prime-power rigidity

The [continuous Fourier threshold](https://github.com/eliottcassidy2000/math/commit/966d14ef08276f495376ee10d0499a3ffe5d7c87) is exactly linear in K. On a finite circular tiling there are two new effects: fractional endpoint cost when an antipode is off-grid, and a stronger cyclotomic obstruction when cells must be binary rather than gray.

**One blind harmonic, gray cells.** Let 0≤f_j≤1 on Z/N, with f=1 on m consecutive sites and Σ f_j exp(2πij/N)=0. For N even, minimal Σf=min(2m,N). For N odd and 1≤m≤(N−1)/2, exact minimal total is

2m+tan(πm/N)tan(π/(2N));

for m≥(N−1)/2 it is N (the expression at equality is N). This is a pure Fourier observation statement, not a prime claim.

Proof. Center the forced block at c=(m−1)/2 after rotation. Its first harmonic is real positive in that chart, amplitude S_m=sin(πm/N)/sin(π/N). Reflecting any candidate about c preserves feasibility and mass. To cancel the real amplitude at minimum additional mass, fill the largest negative-cosine magnitudes in order (fractional knapsack with unit caps; an exchange from smaller to larger coefficient proves optimality), choosing symmetric fills so imaginary parts vanish. When N even, the antipodal block of m sites has exactly S_m; it fills precisely the m largest antipodal magnitudes, and is disjoint if m≤N/2. When N odd, the antipodal center lies on the opposite half-lattice parity. The m−1 nearest sites around that center are a symmetric block, and the next two extend it to an m+1-site symmetric block. Both are disjoint from I when m≤(N−1)/2. Their amplitudes are S_(m−1), S_(m+1). Since sine increases through these arguments (at the final case S_(m+1)=S_m), the fractional fill of each of the next two sites is (S_m−S_(m−1))/(S_(m+1)−S_(m−1)). Simplify to [1+tan(πm/N)tan(π/(2N))]/2. The total including I is the claimed formula. At the final case all sites filled, and for larger m necessity follows by retaining a forced subblock of that length. Even large m similarly contains half the circle. N=2 trivial; N=1 handled by treating the whole one-site circle as forced.

For m=o(N) the extra odd-grid price is asymptotic π²m/(2N²). It is strictly positive even though it vanishes in the continuum limit.

**Binary cells at a prime-power clock.** Now f_j∈{0,1}, N=p^e, p prime, e≥1. One blind primitive first harmonic alone forces f_j=f_(j+N/p) for every j. Therefore minimal mass over an m-site forced interval equals min(pm,N). Proof: the integer polynomial P(z)=Σ_{j=0}^{N−1} f_j z^j vanishes at a primitive Nth root, so by irreducibility Φ_N(z)=1+z^(N/p)+...+z^((p−1)N/p) divides P over Q. The quotient has degree less than N/p, and multiplication has no overlapping coefficients between quotient translates. It follows that coefficients are identical on every residue class modulo N/p. A consecutive m-site block forces min(m,N/p) distinct residue classes, each of size p; selecting exactly those classes attains the bound. This even holds for arbitrary rational-valued coefficients, not merely binary (but not arbitrary real gray weights).

Example: prime N=5 or any of the five known Fermat primes, one occupied cell plus a blind primitive harmonic forces the entire clock in the binary/rational model, while real gray cells require only the previous two-copy price. This is a precise 3→5 structural distinction and does not prove there are exactly five Fermat primes.

For K|N the prior continuous Chebyshev sign dual also restricts exactly to the lattice, provided δ=m/N and m≤N/K: place the interval boundaries halfway between site centers so the K periodic copies consist of m sites each. The discrete mean of the dual equals its constant coefficient (degree K−1<N); geometric-series cancellation gives the sharp minimum Km, with forced unique copies. For K∤N the one-harmonic case above quantifies the first lost lattice alignment.

Roots: odd/even self-converse tournament cores, prior prime-power Zsigmondy alias, and the 8×8 binary matrix versus gray Ferrers tiling. This extends the peer finite Fourier register and the previous capped/uncapped moment comparison.
