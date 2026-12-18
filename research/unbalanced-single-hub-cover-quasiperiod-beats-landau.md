# A single unbalanced hub beats the Landau counting clock

In [the balanced-component maximum](https://github.com/eliottcassidy2000/math/blob/bd39ea4d9bb4459810ca88250bc6cf345a923de0/research/paired-swap-binary-cover-counting-and-fiber-quasiperiod.md), the maximum optimal-cover quasiperiod is Landau's function g(P/2). The balance condition is essential, even on paired two-edit comparison forests. In the following *single-hub subclass*, the largest log counting quasiperiod on at most P probes is
```
Θ(P^(2/3) log P),
```
already with eventual cost period one. This gives an explicit obstruction to enlarging the balanced RH reformulation to arbitrary paired comparison forests.

## One root converts imbalance to a product denominator

Use one connected component with shore counts (a,a−1), a≥2, and any number of components with counts (i,i+b) for i,b≥1. All can be trees: for a prescribed positive bipartite size take a cross-shore double star. Install its swaps and their complements, and the two base shores. There are only linearly many supports.

At cost 2k, each edge identifies its two weights. Let h be the constant on the hub, u_(b,i) the constant on a peripheral component. Balancing shores forces h=Σ b·u_(b,i). Therefore the common total is
```
k=Σ (ab+i) u_(b,i).
```
Each tuple of peripheral weights gives exactly one cover. Thus the exact-count denominator is ∏(1−z^(ab+i)) with numerator 1, and its least eventual quasiperiod is the lcm of the ab+i. Include types (1,1) and (1,2), if needed, to force the consecutive generators a+1 and a+2. This makes the eventual cost period one and the exact-count sequence eventually counts *optimal* covers. No eventual pole cancellation is possible.

## Many distinct large prime divisors from a single choice of a

Let R grow, A=R³, and take a uniformly among the integers A through 2A. Consider the Θ(R²) coprime types 1≤b,i≤R. Use primes in [R^(9/4), R^(11/4)]. For each type and each such prime p the test p | ab+i selects exactly one residue class for a mod p. A divisor in that interval is unique for a given type (two would have product at least R^(9/2), larger than 2R⁴+R). Hence a fixed type is successful with probability
```
Σ_(R^(9/4)≤p≤R^(11/4)) 1/p + O(R^(11/4)/A)
 = log(11/9)+o(1),
```
where the prime harmonic estimate follows by partial summation from the [prime number theorem](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.full). Some single a therefore makes Ω(R²) types successful. Coprime pairs have positive density, for instance because the union bound for common prime factors costs at most Σ_(n≥2)1/n²<1 of all pairs.

No successful prime can be reused by a distinct coprime type: if p divides both ab+i and ab'+i', then it divides the determinant ib'−i'b, whose magnitude is at most R². Thus the determinant vanishes and the coprime positive types coincide. The common lcm consequently has log Ω(R² log R). The hub and all peripheral components cost O(R³) probes in total, even if every candidate type is installed. Choosing R a suitably small constant times P^(1/3) gives the claimed lower order with at most P probes. The prime averaging is a construction device, not a prime-gap or RH hypothesis.

For the upper order within this subclass, repeated (b,i) types do not increase the lcm. There are O(L²) different types of cost b+2i≤L. If there are m distinct types, at least half have cost Ω(√m), so m=O(P^(2/3)). Each generator ab+i≤P²+P. The product bound on their lcm gives O(P^(2/3) log P). The upper bound is not asserted for multiple imbalance hubs.

Finite example: R=8 and a=835 admit 15 coprime types with distinct prime factors 281,239,179,109,193,251,157,257,223,199,113,173,131,163,191 in the chosen interval. The residue search merely illustrates the averaging proof.

Archive routes: [opposite-clock Smith factors](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc) separate a visible period from marked structure; [the ordinary two-edit quotient](https://github.com/eliottcassidy2000/math/blob/2c2713fe9ef8b3ca502a5ec2caad7b782a731ba2/research/singleton-verifiers-two-edits-tractable-quartic-onset.md) identifies the charge that must be retained; [the Collatz slope warning](https://github.com/eliottcassidy2000/math/commit/741fb5105ec7faf5c37d860494f2f44556c5080b) is a distinct example of reconstructing the marked offset instead of just an averaged rate. Scope: labeled multiplicity counts, not ordered read strings, fixed Rule 30 offsets, or an analytic proof of RH.
