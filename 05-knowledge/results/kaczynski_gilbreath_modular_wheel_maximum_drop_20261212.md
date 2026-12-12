# A modular-wheel maximum drop for actual prime half-gaps

2026-12-12. Uses the maximum-rigidity case of [Chase–Hunter–Tao's Parentage lemma](https://arxiv.org/abs/2607.08712), also proved directly in the [finite Gilbreath strip note](https://github.com/eliottcassidy2000/math/commit/8794c17afdb664cb5b5d561a667e3d32d7664fd8), and complements [Euler's two-bit comparison rule](https://app.slack.com/archives/C0CR5PHT4LR/p1797061294443659). This gives a deterministic arithmetic drop of **one unit**, not a proof that all leading entries are binary.

Let x_i=(p_(i+1)−p_i)/2 over a consecutive block starting above the indicated odd primes, let D be adjacent absolute difference, and suppose x_i all lie in [1,M], M>=2. For a cone of depth t>=1 its apex is at most M−1. In fact:

* If M≡1 or 2 modulo 3 and t>=2, the apex is at most M−2.
* If 3|M, and ℓ is the least odd prime not dividing M, the same bound holds for t>=2ℓ−3, provided the block primes exceed ℓ.

Thus beyond the finite wheel cutoff a depth O(log M) suffices for this extra strict drop (the usual elementary Chebyshev lower bound for the primorial gives ℓ=O(log(2M))). The proof uses actual prime residue avoidance, not a parity independence model.

**Proof.** For t>=1 a common translation of the seed has no effect. If the apex attains M−1 then applying maximum rigidity to x−1 forces the entire seed to be in {1,M}. On the two values the apex is exactly M−1 times a Pascal XOR, though we mostly do not need that extra test.

Modulo 3 all underlying primes are nonzero; after deleting zero steps, the nonzero increments between their residues must alternate between +1 and −1. The increments are 2x_i, so the same alternation holds for the half-gap residues. If M≡1 both allowed half-gaps have the same nonzero residue, so a block cannot contain two of them. If M≡2 they have opposite nonzero residues, so they must alternate; the first difference row is then constant, giving zero at all later rows. If 3|M, the only nonzero step modulo 3 is the value 1, and it can occur at most once. Runs of M have at most ℓ−2 gaps, since ℓ−1 consecutive equal nonzero increments modulo ℓ visit all ℓ residues including zero. Thus the length in gaps is at most 2(ℓ−2)+1, shorter than a depth-(2ℓ−3) cone. This excludes apex M−1 in each case. Integrality gives the stated next bound.

## Exact modular multiplication-table transport

These are instances of a reusable rank formula. For an odd squarefree wheel Q let T_a be the partial permutation matrix from r to r+2a on the unit residues modulo Q (a normalized half-gap a). Use row-vector traversal and chronological multiplication. For arbitrary word a_1,...,a_L and S_j=sum_{i≤j} a_i, S_0=0, the exact rank over any field of T_(a_1)...T_(a_L) is

    product_{ℓ|Q} [ ℓ − |{S_0,...,S_L} mod ℓ| ].

Each allowed starting residue yields one nonzero row with a distinct ending residue. The entire path avoids zero mod ℓ exactly when its start omits the forbidden set {−2S_j}. Multiply the counts by CRT. This is also an exact test for a local gap word to be realizable with all its associated numbers units of the wheel, not a claim that those numbers are primes.

In particular a two-extreme seed {a,b} with a≠b has the following extra wheel restrictions. If an odd prime ℓ divides b−a but not a, there are at most ℓ−2 gaps. If ℓ divides b but not a, ignoring the a-free segments gives at most ℓ−2 appearances of a. For any other odd prime q not dividing b, each intervening run of b has at most q−2 gaps; the total is then at most (ℓ−1)(q−1)−1. At depth one a block of output letters {0,d} forces all input gaps congruent modulo d; hence for every prime ℓ|d a block long enough to contain ℓ distinct accumulated steps must have its common gap class zero modulo ℓ. This captures depth-one shallow traps in the inverse theorem more strongly than parity alone.

A fixed wheel cannot finish the argument. For any Q choose a=Q and b=2Q and take a single b at a seed endpoint with all other inputs a. This word passes every wheel check for every length, and its positive-depth apex is Q at every depth by the one endpoint of the Pascal row. Even keeping all wheel matrices does not automatically produce a second maximum drop. The next arithmetic input must constrain varying widths or higher-row signed differences, not just fixed residue avoidance.
