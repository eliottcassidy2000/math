# A shared adjacency guard reaches logarithmic span

**Exact guard and unconditional sieve corollary.** This improves the near-logarithmic span in [the separate-witness construction](https://github.com/eliottcassidy2000/math/blob/f0e9a9b8a253581f664c742476e90a013a396f94/research/riemann-gilbreath-consecutive-rough-shapes-through-logarithmic-span.md). With a fixed number of marked positions, the total progression modulus can be chosen ≤exp(O_k(H)), instead of exp(O_k(H log H)). Consequently the result there holds uniformly through H≤c_(k,δ) log X, with all the same carry levels and consecutive rough conclusions. No selected site is asserted prime. The [Erdős omitted-prime switch](https://github.com/eliottcassidy2000/math/blob/4c1095f3eb40543676418f0f56b98db490d8146a/research/erdos-gilbreath-one-actual-interior-prime-every-ferrers-chamber.md) is complementary: it deliberately places one genuine prime, not a log-span uniform guard for all skipped sites.

## Allow small primes to share their witnesses

Keep the six forms 2u±1,4u±1,8u±1 and the admissible selected labels 2u+1+h_i from the previous construction. Suppose all offsets lie in [0,H]. For each odd p≤H choose, initially at random and independently, a seed residue uniformly among those that keep every marked form nonzero mod p. Every such allowable class exists by admissibility. The CRT modulus of this first stage is at most exp(O(H)) by Chebyshev's bound. It is independent of the number of skipped positions.

For a skipped even offset t, the unique residue making 2u+1+t zero mod p is available unless p divides

    Δ(t) = [ ∏_i (h_i−t) ] · t(t+2) · [(2(t+1))²−1] · [(4(t+1))²−1].

Indeed at the skipped root the marked residues are h_i−t, −t, −t−2, −2(t+1)±1, and −4(t+1)±1. If that residue is available, the chance the skipped label survives that prime is at most 1−1/p, because the random choice is uniform on at most p classes. Thus its chance to survive the first stage is

    ≤ C/log H · G(Δ(t)),    G(n)=∏_(odd p|n)(1−1/p)^(-1),

for H≥3, by Mertens' estimate. Primes dividing Δ are *skipped witnesses*, not a reason to exclude the given t.

## Why the mean collision penalty stays bounded

The factors of Δ are k+6 linear forms f_j(t), with slopes in {±1,2,4}, and 1≤|f_j(t)|≤4H+5 on the skipped even offsets. Duplicate factors cause no problem. By Hölder, it is enough to bound the average of G(f(t))^r for each such form with fixed r=k+6. Expand

    G(n)^r = ∑_(odd squarefree d|n) a_r(d),
    a_r(d) = ∏_(p|d) ((1−1/p)^(-r)−1).

All coefficients are nonnegative and a_r(p) ≪_r 1/p. Every odd d is coprime to the slope of f. Thus on the interval of length H it divides at most H/d+1 values of f, even before restricting to the skipped even sites. We sum only nonzero values of f, so d≤4H+5. Now

    Σ_d a_r(d)/d < ∞,
    Σ_(d≤4H+5) a_r(d) ≪_r (log(2H))^(O_r(1))

by the corresponding Euler products. Hence the sum over t of G(f(t))^r is O_r(H), uniformly in the offsets, and the same is true of G(Δ(t)). The expected number of skipped even offsets still surviving is O_k(H/log H). Some actual assignment of small-prime classes meets that bound. For example one could find it by successive conditional expectations; no probabilistic property of primes is assumed.

Assign each remaining offset a different new witness prime >4H+5 and ≤C_k H log(H+2), as before. Their total log cost is O_k((H/log H)log H)=O_k(H). The final CRT system gives a genuine prime divisor to every skipped offset (odd offsets are even integers); it leaves every marked form nonzero at every guard prime. Thus Q≤exp(O_k(H)).

Substituting this Q into the [previous chamber remainder estimate](https://github.com/eliottcassidy2000/math/blob/f0e9a9b8a253581f664c742476e90a013a396f94/research/riemann-gilbreath-consecutive-rough-shapes-through-logarithmic-span.md) requires only Q≤X^(δ/4), which now permits H≤c_(k,δ) log X. Every guard prime is still O_k(log X log log X), below X^β for the previously chosen β. The proof works with the same u for the sandwich, the marked shape, and the Ferrers phase.

The mechanism is relational: one residue choice can explain many skipped positions, and its cost is controlled by its collisions with *all* marked forms. But packaging that relation in a growing wheel still leaves the endpoints' simultaneous primality, and the link back to the fixed leading wall at 2, untouched.
