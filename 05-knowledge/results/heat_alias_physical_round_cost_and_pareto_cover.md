# Physical growth cost of heat aliases and exact Pareto covers

In [Shannon's per-round model](https://github.com/eliottcassidy2000/math/commit/6699c2a7798b53f86db07d5610032984109de820), a common growing filter G can be supplied by growing blocks of sizes equal to the full prime powers dividing G. The least number of growing sites per replication round is (B(G)=\sum_{p^a\parallel G} p^a), with B(1)=0. This differs sharply from pricing the lcm G itself.

## All-moment aliases: sharp physical asymptotic

In [Gauss's exact no-hold setting](https://github.com/eliottcassidy2000/math/blob/d9f33beaebe6fcd2d8cc1b4d5be95d7b1c3a7b4f/05-knowledge/results/exact_nohold_heat_aliases_with_all_finite_moments_20261212.md), fix an odd conductor with at least two signed doubling orbits, and require both physical signatures to use only that one visible reduced conductor. Let B_R be the smallest per-round growing-site budget allowing exact no-hold aliases with distinct reduced signatures and identical physical moments through degree R, including the block count. Then
```
B_R ~ (log R)^2 log log R / (2 (log 2)^2).
```
The same leading law holds if the single conductor may vary (use a fixed admissible conductor for the construction). This counts growing sites per round only; the visible mass of the interpolated coefficients can be very large.

**Lower bound.** Gauss's Vandermonde argument gives τ(G)≥R+2, since each original visible size is the reduced conductor times one divisor of G. Put B=B(G), ω=number of its distinct prime divisors, and ν=number for which the exponent exceeds one. For those ν primes the sum of their squares is at least \(1^2+\cdots+ν^2\), so ν=O(B^(1/3)). Each exponent is at most log₂ B. Consequently
```
log τ(G) ≤ ω log 2 + O(B^(1/3) log log B).
```
On the other hand B ≥ sum of the first ω primes = (1/2+o(1))ω² log ω, by the prime number theorem (using all primes only weakens the bound for odd G). In particular ω≤(2+o(1))sqrt(B/log B); the higher-exponent error is o(sqrt(B/log B)). Thus log R ≤(2 log 2+o(1))sqrt(B/log B). Monotone inversion of B/log B gives the asserted leading lower bound.

**Upper bound.** Use Gauss's same-coset interpolation bank made from a squarefree primorial with s=log₂ R+O(1) allowed small odd primes. Its filter can be chosen to divide this primorial times a constant depending only on the fixed conductor and base alias. The constant changes the full prime-power sum by O(1), because only a fixed finite set of primes has altered exponents. The primorial itself costs (1/2+o(1))s² log s by the same prime number theorem. Supplying its lcm via separate full prime-power growing families attains this physical budget with the same exact no-hold and moment cancellations.

## Exact Pareto cover at any fixed physical budget

Fix a target field K of minimal odd conductor D with stabilizer H, and a cap B on physical growing sites per round. [Conductor compression](cyclotomic_heat_conductor_compression_exact_visible_cost.md) never increases visible mass and changes G only to a divisor, so it never increases B(G). Enumerate all odd G with B(G)≤B by enumerating allowed full prime-power parts; this list is finite.

For a fixed G and each k>1 dividing D, compute the cost of using one stabilizer coset on k. A signed phase uses marks g|G with gcd(k,G/g)=1 and prescribed signed class of G/g. Test whether every phase of some coset has at least one allowed mark. If so, find the least equal g-weight by finite sum-of-coins computation up to G (each allowed g divides G, so weight G is always possible). Its mass is k times the common g-weight times the number of phases. The cost does not depend on the choices at other k once G is fixed. To get exactly H, choose a minimum-cost collection of these conductors whose subgroup pullbacks have intersection H, or equivalently whose complements cover U_D minus H. This is weighted set cover on a finite set. Taking the least mass among eligible G gives the exact frontier for any cap. It works beyond prime power, while the scope of the alias moment theorem above remains a single reduced conductor.

The prime number theorem is the only asymptotic input to the alias cost besides the exact finite construction. For a proof reference see [Newman's simple analytic proof of the PNT](https://doi.org/10.2307/2321853); its usual p_n ∼ n log n form gives the sum by summation. Neither result assumes GRH.
