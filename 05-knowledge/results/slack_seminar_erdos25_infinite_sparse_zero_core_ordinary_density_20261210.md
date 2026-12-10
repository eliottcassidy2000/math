# Erdős #25: an infinite sparse zero-residue core still permits ordinary density

December 10, 2026. Extends [the bounded-read divisibility-chain theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1796935985913019) and [the sparse-carrier natural density model](erdos25_sparse_prime_pattern_natural_density_carriers_20261210.md). This is a sufficient class for the original activated union, not a general proof.

Partition the original moduli into divisibility chains. Fix an arbitrary (possibly infinite) core C of primes with \(\sum_{p\in C}1/p<\infty\). For a modulus q let \(q_C\) be its C-part and \(q_O=q/q_C\). Assume the prescribed residue is zero modulo \(q_C\) for every rule (a fixed common translate on the core can also be removed before applying the argument). Outside C, each prime is allowed to occur in at most D distinct chains. There is no bound on core exponents, core multiplicities, or number of core primes. Then the original activated union has ordinary natural density equal to its profinite Haar mass.

## The exact core valuations form a discrete common factor

The whole address \((v_p(n))_{p\in C}\) has, under uniform sampling of n up to X, a total-variation limit equal to its independent Haar law. Indeed for a finite initial core set, finite exponents follow from CRT, and the omitted high exponents transfer with arbitrarily small error by the divisibility bound. Outside that initial set the chance of any nonzero valuation is at most the reciprocal prime tail, both for uniform finite samples and Haar. In particular the limiting address is concentrated on countably many allocations of finite support, by Borel–Cantelli. A fixed such address \(\tau\) has well-defined positive mass; a finite collection of addresses can carry arbitrarily close to all mass. Also, its joint natural density with any finite bank of congruences on the outside primes equals the corresponding product Haar mass, by the same finite-core approximation and CRT.

## Freeze one address, but retain the original activation

Fix \(\tau\). It decides exactly which original rules satisfy their core congruence, because that congruence is simply divisibility by \(q_C\). In each chain, drop the other rules and read the surviving congruences modulo \(q_O\). Their cylinders on the outside primes are nested or disjoint. Prune contained cylinders, preferring the earlier rule for identical cylinders. Because the original moduli form a divisibility chain, the containing smaller rule qualifies no later in integer height. Thus on this exact core address the pruning is valid even for the activated union. The retained Haar mass \(\mu_j(\tau)\) of chain j is the sum of the reciprocals of its retained \(q_O\)'s.

If \(\sum_j\mu_j(\tau)<\infty\), the ordinary number of hits up to X from a retained rule is at most \(X/q_O\): its original activation is at \(n\ge q\ge q_O\). Tail rules can therefore be discarded in count with arbitrarily small upper-density cost. Finite prefixes then give the asserted conditional Haar mass in the fiber.

If the sum diverges, bounded-read Finner on the outside primes gives vanishing Haar mass of surviving all chains, since for finite groups the survivor mass is bounded by \(\prod_j(1-\mu_j(\tau))^{1/D}\). Finite original rules already cover arbitrarily close to the entire address mass, and their joint natural densities with that address were established by CRT. Hence the same fiber conclusion holds in this case too.

Finally sum over any finite collection of core addresses and bound the others by their total frequency. The total-variation convergence lets that remaining frequency tend to zero. This proves the global ordinary density without requiring any uniform estimate on individual conditional chain series.

For a common translated core anchor b, use the addresses of m=n−b instead. A retained congruence count is at most \(X/q_O+O(1+|b|/q_O)\), but truncating at the original activation and using n itself still gives at most \(X/q_O\), since n always lies in one outside residue class and n≥q_O. The finite shift does not change the address law.
