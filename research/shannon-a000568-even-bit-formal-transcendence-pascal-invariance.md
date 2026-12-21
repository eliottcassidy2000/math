# The first normalized even tournament bit is transcendental as a binary formal series

This extends the [recurring sector arrival bit](./euclid-a000568-every-even-cycle-sector-first-two-bits.md) and the [A000568/Gilbreath/MRB dictionary](./shannon-a000568-gilbreath-mrb-coherent-walsh-bank.md). It gives an unconditional finite-state obstruction, not a statement that computing A000568 is undecidable.

Let b(m) be the first bit of U(2m)=A000568(2m)/2^m for m≥4, with a finite arbitrary prefix chosen to agree with the sector formula. The existing totient read gives
b(m)=1 iff m=2 or m=p^j for an odd prime p≡3 mod4, j≥1.
Each even-cycle sector's leading bit is a translate of this same tape.

**Theorem.** This tape is not automatic in any integer base ≥2. In particular its formal generating series B(z)=Σ_m b(m) z^m is transcendental over F₂(z). The same is true for every fixed positive-order Pascal/XOR difference of the tape and every fixed translated even-sector arrival tape.

Proof. Primes in the class 3 mod4 occur with counting function ~X/(2 log X); the extra prime powers contribute O(√X log X). Thus the count of ones through X is asymptotic to X/(2 log X). A finite base-q digit automaton would give an impossible asymptotic: pad inputs to equal length L by leading zeros (possible by adding a waiting-start state), feed independent uniform digits. The accepting-output probability is then b-count through q^L divided by q^L, asymptotic to 1/(2L log q), so tends to zero but not exponentially. In any finite Markov chain of states, if any reachable recurrent class has an accepting state, there is an infinite subsequence on which acceptance probability is bounded away from zero (use the stationary distribution on its cyclic classes). Otherwise acceptance can occur only before transient states are absorbed, and decays exponentially: there are bounded length paths out of the transient set with uniformly positive probability, giving a geometric bound by iteration. Either outcome contradicts the required probability.

By the original [Christol–Kamae–Mendès France–Rauzy theorem](https://www.numdam.org/item/10.24033/bsmf.1926.pdf), algebraicity of a binary formal series is equivalent to 2-automaticity. Therefore B is transcendental. If D is the forward XOR difference, multiplying the generating series by z gives
z Σ_m (Db)(m)z^m=(1+z)B(z)+b(0).
Iteration shows that the generating series of D^r b is (1+z)^r/z^r times B plus a rational function. If it were algebraic then B would be algebraic. Translating a sector adds or removes only a finite prefix and a monomial factor. This proves all stated variants.

## Exact linear rank consequence

In the first X indices, the support has asymptotic size X/(2log X), and its last member is (1−o(1))X by the prime number theorem in progressions. Accordingly there is a gap of at least (2−o(1))log X between consecutive ones within the prefix. If a one at index m is preceded by k−1 zeros, the Hankel k×k matrix (b(m−k+1+i+j)) has 1 on its antidiagonal and 0 below that diagonal (in the sense i+j<k−1), so determinant 1 in F₂. For a fully observed prefix through N use X=N/2 so that the rightward extension through m+k−1 lies within N (or take any smaller k if the gap is exceptionally long). Thus finite marked Hankel read banks have rank at least (2−o(1))log N as N grows, and no fixed linear recurrence can read the full normalized bit tape.

The recursive arrival bits of the increasing tournament spectrum therefore carry unbounded arithmetic memory even though each individual sector's lowest-bit formula is a simple translate. Every fixed Gilbreath-style difference remains transcendental as a formal binary series: the finite stencil does not remove that complexity.

This is not a claim about the automaticity of prime-indexed colors, about arbitrary nonlinear cellular automata (which can be universal), or about rationality/transcendence of the real MRB constant. It separates a finite-state digit decoder from the exact divisor recurrence for A000568.
