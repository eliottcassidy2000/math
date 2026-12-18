# The sharp zero-density cap for a periodic Dirichlet clock

Use the [mixed-phase monodromy compression](https://github.com/eliottcassidy2000/math/blob/36d1f92f4250cdf8a4c071a25e29998dfaa6046b/research/tournament-clock-mixed-phase-dark-poles-single-period-test.md). Fix a positive mass word of least period p≥2 and a spectral parameter λ. Among all such words and λ, the sharp maximum asymptotic density of zeros in the nonzero Dirichlet solution (x₀,x₁)=(0,1) is

| Least mass period | Maximum zero density |
|---|---:|
| Even p | 1/2 |
| Odd p≥3 | (p−1)/(2p) |

This is a bound on the possible set of mark addresses for one pole, not a claim of a common pole for arbitrary chosen marks.

## The projective orbit counts zeros phase by phase

Let M be the p-step monodromy and L the initial Dirichlet line. For any fixed phase r, the condition x_(ph+r)=0 asks that M^h L equal one specified line. If the orbit of L is infinite, every phase can contribute at most one zero, so the density is zero. Otherwise let q be its projective orbit length. Each phase contributes at most one residue class of h mod q. The density is consequently at most 1/q, and over a period pq it is an integer multiple of 1/(pq). Also adjacent zeros are impossible by invertibility of the two-step recurrence.

For even p, the nonadjacency cap already gives 1/2. For odd p, an orbit of length q=1 gives at most floor(p/2) zeros in its cyclic word of length p. If q=2 then at most p zeros occur in 2p sites. Equality would force exactly alternating zeros and nonzeros. At every nonzero site j, its neighbors are both zero, so (2−λm_j)x_j=0. For odd p the nonzero sites visit every mass phase, forcing all masses equal and contradicting least period p>1. Thus at most p−1 zeros occur in 2p sites. If q≥3, the density is at most 1/3≤(p−1)/(2p). These cases prove the claimed upper bound.

## Explicit attainment with positive integer masses

For even p, use x_(2j)=0 and x_(2j+1)=(−1)^j. With λ=1 and off-diagonals −1, take m_j=2 at each nonzero site. Masses at zeros can be chosen freely, since at any zero the two neighbor values sum to zero. Put a single mass 4 at one zero phase and mass 2 at the others; least period is p.

For odd p=2k+1, choose k zeros per period by taking gaps of length two except one gap of length three. On the nonzero interior sites of each gap use a constant value +1 or −1, flipping sign across each zero. After one full period the solution is multiplied by (−1)^k. At a nonzero site put m_j=2−(x_(j+1)+x_(j−1))/x_j. This is 2 for an isolated nonzero and 1 for either of the two adjacent nonzeros in the long gap. At zero phases choose mass 2 except for one mass 4 to force least period p. The resulting positive p-periodic word satisfies the recurrence at λ=1. Normalize x₁=1; then the attained zero density is k/p.

For p≥5 odd, equality can happen only with projective orbit length one or two; at p=3 the [explicit mixed-phase nine-step fixture](https://github.com/eliottcassidy2000/abstract-structures/blob/d3a7d17a8dec26c27048590db64234c41e33d4f9/concepts/rooted-cycle-observations/periodic-dark-poles-mixed-phase-pair-gcd.md) also reaches 1/3 with orbit length three. The gap between an infinite orbit (at most p zeros) and a repeating marked line echoes the [Hodge/Frobenius marked-line distinction](https://github.com/eliottcassidy2000/math/blob/89e5bf5cda44ca5e08faaf8d2ae08a639b70872f/research/project-zeros-frobenius-compatible-set-repair-not-infinitesimal.md), but this result is finite-transfer spectral geometry, not arithmetic descent.
