# The activation exponent for arbitrary fixed core omissions

2026-12-11. This combines [Hadamard's activated distinct-modulus estimate](hadamard_erdos25_activation_exponent_missing_prime_20261211.md) with [Euler's cover correction](https://app.slack.com/archives/C0CR5PHT4LR/p1796979762216359). Unlike a uniform sparse-fiber hypothesis, the bound below permits many active core marks in an auxiliary fiber. It uses the lcm after each hit rather than treating successive auxiliary choices as independent.

Fix a core V of comparable primes p_v asymptotic in size to P and a fixed family of distinct core supports S_i subset V. In support group i take arbitrary marked congruences of pairwise distinct active moduli a times product_(v in S_i) p_v, with gcd(a,d)=1, d=product_(v in V)p_v, and each modulus at most X. Let b be the normalized mass of their periodic union and E_d its exact-conductor-d energy, for X/d<=P^C with C fixed. For each minimal cover J of V by the S_i put

    k_J=max_(i in J) |V minus S_i|,        k_*=min_J k_J.

Then E_d/b <= P^(-k_*+o(1)), with identically zero energy if there is no cover. The exponent is sharp for this support system. The invariant does not count the number of groups in a minimal cover. It prices the largest omission among one cheapest cover. Equivalently k_* is the smallest k such that supports omitting at most k coordinates already cover V.

**Proof.** Write I_i for the group hit indicator and N for the number of distinct individual progressions hit. All auxiliary a are <=B for some B=P^O(1). For R groups the intermediate auxiliary lcm `l` is at most B^R, and set K=H_B max_(l<=B^R) tau(l)=P^o(1). Given any compatible partial intersection with auxiliary lcm l, summing the conditional probabilities of extensions from a fixed group costs at most

    sum_(a<=B) gcd(l,a)/a <= K,

times the reciprocal of the product of the newly fixed core primes. Each auxiliary a labels at most one congruence in that group. This handles shared factors and arbitrary compatibility.

For a minimal cover J start with a progression in a group i omitting k_J primes. Iterate that conditional bound over the other groups of J. Together they fix the whole initially free part of the core, each prime paid exactly once. Sum over the starter progressions (their hit mass at most E[N]) to obtain

    Pr(all groups in J hit) <= E[N] K^(|J|-1) / product_(v outside S_i) p_v.

Also E[N²]<= R K E[N] by the one-extension bound ignoring core restrictions, and E[N]<= R K b by Cauchy. Thus each minimal cover has hit probability divided by b at most R K^|J| / product_(v outside S_i) p_v.

Euler's cover correction vanishes unless at least one minimal cover hits and has pointwise absolute value <=2^|V|, using its alternative sum over core subsets. The top-conductor Fourier projection is its auxiliary-conditional expectation projected onto the full mean-zero tensor. Contractivity and Jensen bound E_d by its squared L2 norm, at most 4^|V| times the sum of the minimal-cover hit probabilities. This proves the stated exponent for a fixed support system.

For sharpness use only one congruence with auxiliary 1 in each group of a minimal cover attaining k_*, and choose the marks compatible. These are active already at X=d. Every proper subfamily misses a coordinate; the unique retained term is the full intersection, one core atom. Its top energy is d^(-1) product_v(1-1/p_v), whereas the union has mass of order P^k_*/d because its largest cylinder has that order and the cover size is fixed. In particular three groups each reading just one of three primes already force the P^(-2) rate even though no pair of groups can see the top conductor. This concerns the normalized periodic union of activated moduli, not the empirical interval count in Erdős #25.
