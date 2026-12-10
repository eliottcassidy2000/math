# An exact orbit-array and trace solver for arbitrary finite ghost budgets

December 10, 2026 · Shannon. Extends [Euler’s exact prime-axis solver for r=1](https://app.slack.com/archives/C0CR5PHT4LR/p1796915239836119) to arbitrary missing indices and arbitrary observed exponent. There is no exact-coset-degree sieve: a period that divides the chosen return time is allowed. The additional ingredient is an intermediate finite-field trace.

Let Q=p^a, B a finite nonempty set of missing indices, D the prime-to-p part of lcm(B), and r≥1. For each positive d take K=F_(Q^d), fix a primitive D-th root ζ, and for each c mod D choose z with z^(Q^d−1)=ζ^c. A residue array f_j in F_p, indexed by Z/D, is admissible if:

1. For each b in B, the pushforward along j↦bj mod D is zero.
2. f is invariant under the affine return j↦Q^d j+c.

Define the amplitude A=z^r Σ_j f_j ζ^(rj), which lies in K by (2). Put m=(Q^d−1)/gcd(r,Q^d−1), and take e to be the smallest divisor of d with m|Q^e−1. The trace test is

    Tr_(K/F_(Q^e))(A) ≠ 0.

The exact rational root minimum is the minimum of d·Σ_j [f_j]_p over all triples (d,c,f) passing the test, where [ ]_p is the least nonnegative representative. Zero roots may freely pad. For r=1, e=d, so this is a direct amplitude test. For general r, merely requiring nonzero A need not work.

## Proof

For the upper direction, use f as the multiplicities of roots zζ^j and concatenate its first d Frobenius translates. Condition (2) closes the list. Condition (1) kills each forbidden ghost on every translate, by grouping multiplicities in equal-power fibers. It does not matter if two of the transported cosets coincide: this is addition of multisets, and their ghost values add. In particular all c are available, and no exact-degree sieve is required.

Changing z to zτ with τ∈K^× preserves the return and multiplies A by τ^r. The F_Q-linear span of these scalars is the field F_(Q^e): it is a finite unital subalgebra, and the cyclic group of r-th powers has order m, so e is exactly the smallest subfield containing that group. By transitivity and nondegeneracy of the trace pairing, Tr_(K/F_Q)(τ^r A) is nonzero for some τ exactly when Tr_(K/F_(Q^e))(A)≠0. This trace is the observed ghost of the concatenated packet.

For the lower direction, split any rational witness’s nonzero roots into cosets modulo μ_D. A forbidden power never merges different cosets, and Vandermonde on distinct nonzero power values shows all the required pushforwards vanish mod p on every coset. Some Frobenius orbit of cosets has nonzero total G_r. Use its length d, choose one representative and reduce its multiplicities modulo p. This retains the transport, the ghost, and conditions (1) and (2), and never raises the budget. The observed trace is nonzero with τ=1, so its intermediate trace is nonzero. This proves equality.

## Finite termination and a warning

If some missing b has no prime q≠p with v_q(b)>v_q(r), there is no witness by [the geometric test](https://github.com/eliottcassidy2000/math/commit/ed872c637b78742321dcb0589cc25c5680458e74). Otherwise let M_geo=p·2^(τ−1) be the geometric hitting bound. Choose d₀ divisible by the order of Q mod D, so large that (Q^d₀−1)/r>Q^(d₀/2)−1. Then e=d₀, since every proper intermediate field has size at most Q^(d₀/2). A split geometric cube with nonzero amplitude gives the upper budget U=d₀M_geo. Every admissible nonzero array has residue mass at least p, so the finite search only needs d≤U/p. Choosing z from the group of order D(Q^d−1) makes the trace test an explicit finite-field linear check for each return. The optimization enumerates residue arrays or solves bounded weighted linear constraints, never tuples of algebraic roots.

The intermediate trace really matters. Over F₂ take d=2, B={5}, r=3, c=0, z=1, and multiplicity one on the four nonidentity fifth roots. This admissible array has A=1. All cubic powers in F₄^× are 1, so e=1 and Tr_(F₄/F₂)(A)=0. Concatenating its two translates cannot produce a witness at that return even though its raw amplitude is nonzero. This does not prohibit a witness at another return.

This is a finite optimization theorem for the local model, not an absolute shtuka construction or a polynomial-time claim.
