# A fixed physical factor-bank radius misses actual prime corridors

**Proved, fixed-mask arithmetic only.** This extends [the cross-launch factor-bank audit](https://github.com/eliottcassidy2000/math/blob/6c961d44af1968f492fb5b8588f3eda152457e08/research/gilbreath_shared_factor_reach_and_endpoint_conditioned_crt_20261214.md). It does not select the hot set of a prime-derived fold and does not bound reach measured in prime-launch ranks.

## Exact density

Fix a finite nonempty set A of positive trial half-gap addresses, integers H,B≥1 with B≥max A, and a finite set S of primes containing every prime at most H. Extra primes in S can be all prime divisors of an arbitrary fixed cache of auxiliary integer labels. For ℓ in S let
```
nu_ell = #({-2a mod ell : a in A} minus {0}).
D(A,S) = product_{ell in S} (1 − nu_ell/(ell−1)).
```
Among prime launches P, the relative natural density of the following event is exactly D(A,S):

* The immediate next prime is above P+2B.
* Every P+2a for a in A is coprime to every prime in S.

Consequently every named label is composite, misses the wheel and cache, and shares no nontrivial factor with **any** other odd integer at physical distance at most 2H. This gives the same obstruction even if an online verifier can consult every odd label in its physical lookback window, rather than just marked labels. Ignoring finitely many early primes where an integer is nonpositive has no effect.

**Proof.** For P larger than S, exclude zero from the possible P residues mod ℓ. The other forbidden phases are exactly the nu_ell phases. CRT counts the joint reduced classes, and the prime number theorem in fixed arithmetic progressions ([proof notes](https://ocw.mit.edu/courses/18-785-number-theory-i-fall-2021/mit18_785f21_lec18.pdf)) gives relative density D. For a fixed j≥1, the event that both P and P+2j are prime has relative density zero: discard finitely many P, then retain only reduced residue classes avoiding −2j at every prime ℓ≤T not dividing 2j. The same theorem bounds the upper relative density by the product of (1−1/(ℓ−1)). That product tends to zero by divergence of the prime harmonic series; first take the limit in P with T fixed, then let T tend to infinity. Remove the union of these null events for 1≤j≤B. Finally, a common divisor of two odd integers divides their nonzero half-difference, so any prime factor of it would be at most H. Conversely, if the least prime factor of n is ℓ≤H, the full odd window around n contains n+2ℓ (and n−2ℓ when positive). This pins the exact distinction between physical and rank reach.

## Boundaries and an actual consecutive-prime fixture

If {0}∪2A is admissible (misses at least one residue at every prime), D is positive for every finite S. If a prime in S sees every residue there, D is zero. No distribution hypothesis about prime tuples is used. In particular A={1} works for arbitrarily large H and arbitrarily long *fixed* initial composite corridors. As a separate constructive certificate, choose one fresh prime q_j>B, q_j∉S per j≤B (take q_j>2B), and impose P≡−2j mod q_j; fix one permitted phase at each prime in S. This pins a reduced CRT class and forces all the desired composites. It is the finite, individually assigned counterpart of the archive's [Sierpiński covering-period work](https://github.com/eliottcassidy2000/math/commit/2ee8db5170d084cfca1331b311eed027f2cc505d): there a divisor covers a whole class of exponents, whereas here independent divisor classes cover a bounded list of physical addresses. Nothing in that finite assignment asserts one finite bank covers a growing corridor.

For A={1,3}, B=3, H=13 and S={2,3,5,7,11,13}, the local factors are 1, 1/2, 1/2, 2/3, 4/5, 5/6, giving exactly 1/9. Direct trial division gives consecutive primes 1511 and 1523. The named labels are 1513=17·89 and 1517=37·41; the other odd intermediate labels are 1515, 1519=7·217, and 1521=39². Neither named label has any full-window sharing witness at half-distance ≤13. As a hostile case, A={1,2} is blocked by ℓ=3 no matter how the factors above the wheel are selected.

For S consisting of the primes ≤H and fixed admissible nonempty A, D is asymptotic to a positive constant times (log H)^(-|A|) as H increases: beyond the prime divisors of the nonzero offset differences, nu_ell=|A|, so the local factor divided by (1−1/ell)^|A| differs from 1 by O_A(ell^-2). Apply [Mertens' product](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf). This is the asymptotic of the *fixed-H densities*, not a claim about H growing with P.

## Marked transfer and stopping point

[THM-3426, rough-composite odd-interval collision](https://github.com/eliottcassidy2000/math/blob/db7e20ee143ad97e27af8d4a44af014957e62800/01-canon/theorems/THM-3426-rough-composite-odd-interval-collision-and-dyadic-clique-law.md) likewise uses roughness to turn a short integer relation into a unit. Here the map is instead (center, neighboring label) → half-difference; its exact short-gcd obstruction persists even when the center is known to be composite. The two incidence carriers are not interchangeable.

The [critical-escape paper, §5](https://arxiv.org/html/2612.01919v1#S5) telescopes the normalized tail escape functions, then uses the chain rule and degree-weighted fibers to count critical points by birth stage. In our setting retaining launch and address is likewise essential, but the escape identity gives no independence between fold-defined hot addresses and residue cylinders. Our density computation conditions on a *fixed* mask and on P prime, not on a specified later endpoint prime, a paid successor, an actual hot mark, or on the actual suffix budget. A bounded radius measured in neighboring prime launches also need not give a bounded physical interval. For the proof dialogue, the next test is whether fold-selected hot masks avoid these positive-density residues; otherwise one needs nonlocal anchors, direct factors, or enough genuine suffix payments.
