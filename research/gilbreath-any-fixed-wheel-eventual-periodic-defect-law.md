# Every fixed odd wheel has an eventually affine-periodic tent defect law

The [four exact tables](https://github.com/eliottcassidy2000/each-problem/commit/51bcd1154778d9fd217353d80824ee73a62198d3) find additive periodicity by replay. Here is a general reason a replay must eventually close, even for a fixed entrance. On any fixed odd modulus D, with unit scale, the minimum number of nonunit labels is eventually affine-periodic in the tent parameter. The same conclusion holds with prescribed compatible endpoint residues or with the palindrome/negated-reflection seam. They share one asymptotic slope; the periodic correction and onset may differ. This is a fixed congruence-wheel statement, not about actual primes.

## A bounded-cost bridge between all states

Normalize labels by 2s and half-gaps by s modulo D. Use the state (g,x), where g is the latest gap and x the latest label. Each rising step of magnitude t updates g by ±t and then adds the new g to x. Let L=D(D−1). From any initial state and clock phase, every state is reachable after exactly L rising steps.

In fact, start with all minus signs. Turning step j within the block to plus adds the endpoint vector (2t, 2t(L−j+1)). Use only the two phase classes t≡1,2 mod D. Each occurs D−1 times, and each class contributes one constant vector modulo D. The two j-classes differ by one; the determinant of their endpoint vectors is ±8, a unit modulo odd D. Choosing anywhere from zero to D−1 plus signs in each class realizes every residue coefficient and hence every endpoint. This bridge costs at most L bad labels, with no admissibility conditions on those intermediate labels. It applies after any time, not only after the initial tie.

## Why normalized min-plus has to repeat

Charge one when a new label is nonunit. Take any nonempty initial state bank after the first two equal gaps, allowing arbitrary finite initial charges for the first three labels. Let F_t be the minimum price vector and m_t its minimum. For t≥L, each coordinate of F_t is at most m_(t−L)+L by the bridge, and m_t≥m_(t−L) by nonnegative prices. Consequently all F_t−m_t entries lie in {0,…,L}. The normalized update is deterministic when the phase t mod D is remembered, so it must eventually return. The unnormalized vector then returns up to one additive integer and gives an affine-periodic law, with period a multiple of D. The finite bound D(L+1)^(D²) is a state-count bound, not an efficient worst-case estimate.

Any two fixed nonempty starting banks have min prices differing by O_D(1) uniformly in t: steer in the first L steps of either to any state, then start an optimal t−L trajectory from the other bank at the original phase. Discarding L steps at the end of an optimal path cannot increase cost. Thus their asymptotic slopes agree.

For a complete tent, use two banks, one with the normalized last endpoint negated on the reverse run. A rising half ending at (g,x) mates with reverse state (g,g−x). Correct for the two shared central labels by subtracting bad(x)+bad(x−g). The minimum over seams therefore inherits a common multiple of both affine periods, with slope equal to the sum of both half slopes. For a palindrome with one fixed entrance and output the opposite endpoint, restrict to x=g/2 and double the half price minus the very same two central indicators. This nonempty seam is reachable at every parameter t≥L by the bridge. Its slope is the same as the unmarked full tent's, even though its small-width defect profile may be worse. Compatible residues lift to positive signed-gap packets by adding large modulus multiples to the base gap and start; this invokes no primality claim.

## A reusable consequence

This proves affine periodicity for any fixed positive wheel after removing the primes dividing scale and treating their trivial gap condition separately, or directly for a fixed full CRT state model in the unit-scale case stated above. It explains why exact reflection and endpoint conditions can affect the periodic correction but not the eventual cost per label. It does not assert that the shortest period is D on every modulus, or that the computation is polynomial when D grows.
