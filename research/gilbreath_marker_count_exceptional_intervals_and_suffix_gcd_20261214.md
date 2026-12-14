# More growing-depth prime markers, and an all-moduli scan of the finite obstacle

## 1. Count short exits, not the longest possible exit

**Unconditional conclusion.** For each fixed m≥2 and ε>0, among the first N actual half-gaps are ≫_(m,ε) N^(6/7−ε) disjoint blocks of length L+2, L=floor(c loglog N) for a sufficiently small absolute c, whose first L+1 half-gap residues vanish modulo m and whose last one is nonzero. Every difference row of each block through depth L contains both a multiple and a nonmultiple of m. This is stronger than the earlier [5/12 exponent](https://github.com/eliottcassidy2000/math/blob/1d5492655c22dcc9ca3bd39cae3d20816204a978/research/gilbreath_growing_depth_sign_independent_prime_panels_20261214.md), but is still a global count, not a maximum-run estimate.

Fix q=2m, distinct reduced classes a,b modulo q, and 1/7<θ<1. The following short-progression input uses fixed q. For all large Y, the number of integer starts Y≤y<2Y with no prime b mod q in (y,y+floor(Y^θ)] is
```
 O_(q,θ)(Y exp(−c_q,θ (log Y)^(1/4))).
```
To apply [Harm, Corollary 2.9](https://arxiv.org/html/2507.15334v1#S2.SS2), choose A>7/3 sufficiently close to 7/3 that θ>1−2/A, and choose α=3/4 in the corollary. Thus log(h/(qY^(1−2/A)))≫log Y. For clarity about the density prefactor: [Chen, Theorem 1.4](https://arxiv.org/html/2507.08296v1) gives the slope 7/3 with a (qT)^δ loss. For σ≤σ₀<1 fixed, absorb this into (A−7/3)(1−σ) by choosing δ small enough. Near 1, use the genuinely log-free fixed-modulus consequence of [Jutila, Theorem 1](https://journals.msp.org/mscand/article/download/1943/1942/1974), whose exponent coefficient there is strictly less than 7/3 for σ₀ sufficiently close to 1 (fix Q≥q in its second estimate and take its ε small). Imprimitive characters are handled by the finitely many inducing conductors dividing q. This supplies Harm's Condition 1.2 with bounded g for fixed q, rather than assuming that an arbitrary T^δ factor is permitted in his exceptional-set estimate. The fixed-q zero-free region is the other input in Harm's corollary.

Use [Maynard, Theorem 3.3](https://arxiv.org/pdf/1405.2593) up to a prime x at rank floor(N/2). For c small enough there are ≫_q x exp(−(log x)^(1/6)) distinct prime starts p≤x launching L+2 consecutive primes in class a, within span at most log x. Indeed, choose c so that the exp(C(L+1)) in the theorem is ≤(log x)^(1/7), absorbing the fixed q and log x denominator into the larger power 1/6. Discard p≤sqrt(x). In each dyadic band of the remaining starts, discard any p for which the preceding short-progression input cannot certify a b-prime ahead. Summed over the bands this loses O_q,θ(x exp(−c′(log x)^(1/4))), negligible relative to the Maynard lower bound.

Every surviving start now reaches the first prime in a different class within O(x^θ) in value. Thus each exit is charged by at most O(x^θ) starts, simply by counting possible integer starts in its preceding window; unlike the maximum-run argument this only needs **each charged start** to have a short exit, not its whole run to be short. This leaves ≫ x^(1−θ) exp(−(log x)^(1/6)) exits. All lie before p_(N+1) for large N by the prime number theorem. Attach to each exit the last L+2 primes from the monochromatic run and then the exit prime itself. The resulting half-gap blocks are disjoint even for neighboring runs. The only nonzero residue is on the right edge and is propagated up to sign by each fold, including for composite m. Let θ decrease toward 1/7, and absorb the subpower loss. This also places a power-scale exit bound on the *surviving cores*, but does not place cores in every short interval or establish a Cramér-scale prime-gap bound.

## 2. Scan all odd moduli without picking a list of primes

Given an integer row, replace each nonzero cell by its odd part and leave zeros as zero. A contiguous block is divisible by some odd prime iff the gcd of this new block is >1 or the block is all zero. A **proper** run requires at least one nonzero; its gcd must be >1. Keep suffix gcds at each right endpoint, ordered by extending the suffix to the left. The positive gcds form a descending divisibility chain. There are at most 1+floor(log₂H) positive states when nonzero heights are ≤H, plus a possible zero state. Keep only the earliest start for each gcd. On appending v, send every state g to gcd(g,v), merge equal states keeping earliest starts, and add the singleton. Once gcd 1 is reached it and all further states may be discarded forever for this test. This is exact for every odd modulus simultaneously, using O(log H) gcd operations per cell. Keeping 0 separate is essential; otherwise the result mostly measures already-extinguished cells.

An even simpler scan records proper {0,d} plateaus for every d>1. Track the last nonzero and its value. Whenever the next nonzero differs, advance the left endpoint to just after the previous nonzero. Zeros never force an update. At each endpoint this gives the longest run with constant nonzero value when one is present; if that value is 1, it cannot be a proper plateau of height >1. Record odd heights separately.

### Finite replay

Evolve the first 262,144 consecutive odd-prime half-gaps from 3 through 3,681,151 to row 1,024, through all available columns at each depth. The first entirely binary row is **112**, and the preceding row has maximum **2**. Every deeper row is then binary in this finite triangle. The longest even run and longest actual zero run in the scanned depths are both **29**, first reached at depth 128, columns 52086–52114 (zero-based, inclusive), with support primes 640139 through 642281. The longest runs involving genuine heights >1 are distinct:

| condition | max length | first depth | first starting column | extreme support primes | nonzero entries |
|---|---:|---:|---:|---|---|
| Proper common odd prime factor | 19 | 10 | 83101 | 1063873–1064243 | 6, 6, 12 |
| Proper {0,d}, d>1 | 22 | 13 | 241772 | 3373589–3374197 | 2, 2, 2, 2 |
| Proper {0,d}, d odd >1 | 17 | 29 | 95780 | 1240523–1241249 | 3, 3, 3, 3 |

The length-19 modular example is modulo 3 and has both 6 and 12, so it is not a literal two-valued plateau. A brute-force suffix-gcd oracle checked the matching inclusive odd-divisibility algorithm on 4,096 short tapes. The finite replay is evidence about the distinction between the obstruction classes; it neither estimates infinite longest runs nor completes the three prime targets.
