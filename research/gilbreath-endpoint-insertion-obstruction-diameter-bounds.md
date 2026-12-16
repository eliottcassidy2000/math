# Span bounds for minimally forbidden prime insertion banks

Two mandatory endpoints surround m optional offsets. Require every proper subset of the optional offsets, together with the endpoints, to be admissible; the full set must be inadmissible. This is the wheel-level condition in [the endpoint arity spectrum](https://github.com/eliottcassidy2000/math/blob/48c06e69d91e578ef3ee6fd73ca9b27ffec3a511/research/gilbreath-minimal-visible-prime-clauses-arity-spectrum.md). It does not assert simultaneous primality, let alone that all proper subsets have been observed as consecutive-prime blocks.

**Bounds.** Write p=m+1 or m+2 for the odd obstructing prime. Let D(m) be the least span. With H(k) the least admissible k-tuple diameter (the quantity in Erdős #1204),

    D(m) ≥ H(m+1),
    D(m) ≪ p³ for every eligible p,
    D(m) ≪ p²(log p)^C for a density-one set of eligible primes p,

for an absolute constant C. The first inequality uses that deleting an optional offset leaves both endpoints and exactly m+1 sites, which proves the diameter bound. In particular D(m) ≥ (1/2+o(1))m log m using the [admissible-tuple lower bound in Polymath's Selberg sieve paper](https://link.springer.com/article/10.1186/s40687-014-0012-7), §10.

## Exact arity and simultaneous representatives

Fix a wheel prime p filled by the full set. Each optional site must supply a distinct residue that is absent from the endpoints; otherwise deleting that site would leave the same wheel filled. Therefore the endpoint residues contribute one or two more classes, and p is m+1 or m+2. Conversely, it is enough to choose one offset in each p-class, all simultaneously avoiding zero modulo every smaller prime. For m=p−2, call the smallest and largest of those representatives mandatory. For m=p−1, use two representatives of residue zero as the endpoints, straddling one representative of each nonzero class. Every proper subset passes the p-wheel; all smaller wheels miss zero. No larger wheel can fill, since there are at most p+1 sites and the next prime is at least p+2. All selected integers are odd, so translation to the left endpoint gives even offsets. Neither doubling the span nor multiplying by a primorial is needed.

## Cubic bound for every p

For a nonzero r mod p, run through r+pt. For each prime q<p, exactly one class of t is forbidden. By CRT such a family of forbidden classes is just a translate of the zero classes at all q<p, simultaneously; the permissible t in any interval therefore have maximum gap at most j(P), where P is the product of primes below p and j is the Jacobsthal function. [Iwaniec's Jacobsthal bound](https://www.degruyterbrill.com/document/doi/10.1515/dema-1978-0121/html) gives j(P) ≪ (π(p) log π(p))² ≪ p². Choose all the nonzero representatives as above in a common interval [p+1,C₁p³]. The residue-zero representative p lies below them. When a second zero representative is required, look for a permissible multiple of p just above C₁p³; the same bound controls the wait by O(p³). This yields D(m) ≪ p³ for both arities. Trial sieving bounded intervals also makes the construction effective.

## Near-quadratic bound for almost every p

Take dyadic p∈[Q,2Q] and X=Q²(log Q)^C with C sufficiently large. By the [Bombieri–Vinogradov theorem](https://personal.science.psu.edu/rcv4/Bombieri.pdf), the sum over the moduli in this dyadic range of their worst progression error at both X and 2X is ≪ X/(log X)^A, for any fixed A when C is chosen accordingly. Hence only O(Q/(log Q)^A) moduli have either error above X/(10Q). Prime powers contribute O(√X log² X) to any progression, which is o(X/Q) for C>4. Every nonzero residue of every remaining prime modulus thus contains a prime in (X,2X]. Use these as the nonzero representatives, together with p below them. If needed, choose a right endpoint p·q above 2X with q prime and q≤4X/p (Bertrand); then q>p for large Q, so this endpoint also avoids all smaller-prime zero classes. The span is O(X). With A>1 the excluded moduli are a zero proportion among the primes. The selected primes here are representatives for the modular construction; their translate realizing any proper subset as a consecutive run is a separate condition.

## Transfer to actual primes

Dickson implies every proper subset is realized as exactly the named consecutive-prime pattern: assign an auxiliary prime exceeding the span separately to each undesired site and force that site composite by CRT. The full set cannot consist of primes all above p, unconditionally. This does not give an unconditional all-subsets realization at growing arity.

The new use of the small-wheel interval sieve is different from the [polynomial span compiler for a whole SAT formula](https://github.com/eliottcassidy2000/math/blob/571124b78be3ca54099a193862b7dda8d4d04a17/research/gilbreath-prime-wheel-three-hole-np-hardness-polynomial-span.md): it prices one complete large-arity obstruction, not the simultaneous realization of an arbitrary collection of clauses. Shrinking the general bound toward the narrow admissible-tuple scale remains open here.
