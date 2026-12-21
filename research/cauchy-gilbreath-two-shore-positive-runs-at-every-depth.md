# Two residue shores give literal positive runs at every depth

This extends [Riemann's depth-two construction](https://github.com/eliottcassidy2000/math/blob/36af6ec600c86ae24c522307505ffc7c3daaaeb4/research/riemann-gilbreath-two-residue-shores-positive-runs.md). **Conditional on Dickson**, for every fixed depth k≥2, integer d≥1 and length L≥1, some block of consecutive primes has L entries all literally 2d at depth k of its raw absolute-difference triangle. The positions use only two offset residues at each small odd prime. For d=1 these are literal ones in half-gap units, not just odd values. This is a bulk construction and makes no assertion about the left wall at the prime 2.

## The range bound turns a parity certificate into an integer certificate

For the required L+k retained positions, take b_i=binomial(i,k) mod 2 in {0,1}, indexed from zero, and choose M>d divisible by all primes up to L+k. Use increasing offsets a_i=2Mi+2d b_i. The first half-gap row is M+d δ_i where δ_i=b_(i+1)−b_i lies in {−1,0,1}. At depth two the half-gap row is d times a word over {0,1,2}; every later row remains in that three-element alphabet after dividing by d, because absolute difference maps [0,2] integers back into [0,2].

At each depth k≥2 the normalized row modulo two is the ordinary k-th forward difference of b over F₂. The affine background M cancels at the second row before division, so this holds even when d is even. Pascal's identity gives Δ^k binomial(i,k)=1 exactly over Z. The only odd element of {0,1,2} is 1, so the entire normalized integer row is literally 1. In particular no signed inverse lift or extra residue shore is required for odd depths.

## Admissibility and consecutive placement

Modulo each odd prime up to L+k, the retained offsets occupy at most two residue classes; modulo 2 they occupy only one. A bigger prime cannot be saturated by L+k forms. As in the depth-two construction, force each unretained even site in the full span composite using a different guard prime larger than the span and than L+k. Unretained odd sites are automatically even when the common translation is made odd. CRT combines these guards and safe residues at the small primes. The retained linear forms on the resulting progression remain admissible. Dickson supplies a common translation sufficiently large that every omission is composite (not equal to its guard divisor), so the realized primes are consecutive. No version of Dickson with prescribed small root is used.

## Exact binary carrier and its least period

For a finite stencil of L+k bits, the condition Δ^k b=1 in each of its L valid positions leaves exactly 2^k choices. The first k bits may be arbitrary; the last coefficient in each next stencil equation is one, so the rest are determined recursively. Equivalently the solutions are the restrictions of

    b_i = binomial(i,k) + sum_{j=0}^{k−1} e_j binomial(i,j) mod 2.

These k lower Newton coefficients independently prescribe the first k bits by a triangular system. Within the two-shore model, the parity condition is also necessary for the literal positive run, by the same normalized range argument; thus the count concerns actual integer output for these offset recipes, not merely its shadow.

Let h be the least power of two strictly greater than k. Every displayed carrier has period h by Lucas's parity formula. Its least positive period is exactly h: any strictly smaller least period would be a proper divisor of h and hence at most h/2≤k. But for a word of period 2^j, Δ^(2^j)=1+E^(2^j)=0 over F₂, contradicting Δ^k b=1 when 2^j≤k. Thus arbitrary-depth positive runs in this model have a sharp dyadic period clock. As at the near-dyadic phase seam, the Pascal certificate controls one parity layer; here the bound {0,1,2}, not parity alone, upgrades it to an exact height.

For a quick exact replay, take d=1 and M=10 (admissibility is not needed for this integer-only check), build the binary word via (i & k)===k, and take absolute differences of 2Mi+2b_i. For k=2 the carrier is 0011; for k=3 the carrier is 00010001; for k=7 it is 00000001 repeated, and both odd-depth cases give the same literal 2 in the raw row. There is no new unconditional result about bounded runs on primes.
