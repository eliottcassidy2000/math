# The six-generator Collatz pentagon subgroup is not separable

2026-12-23. Circular pass 9/223. [Source note 000190](https://github.com/anthropics/crypto-notes/tree/main/notes/000190-one-relator-membership-undecidable), README and complete cycles.tex. Its explicit six-generator subgroup H of the pentagon RAAG satisfies
a_1^N a_4 a_1^(-N) in H iff the shortcut Collatz orbit g of N reaches 1,
where g(2x)=x and g(2x+1)=3x+2. The source proof is over all integers. In particular 0 does not reach 1. We prove an additional finite-quotient obstruction, independently of the positive-integer Collatz conjecture.

## No periodic exact saturation
Let f:Z→S be any function to any set, periodic with positive period L. Suppose f(N)=f(g(N)) everywhere. Then f is constant.

First f(2x)=f(x). If L is even then f(x+L/2)=f(2x+L)=f(2x)=f(x); remove every factor 2 from the period. Also f(2x+1)=f(3x+2). Now suppose L odd and divisible by 3. Pick a step h with 2h=L/3 modulo L (2 invertible). Then f(2(x+h)+1)=f(3(x+h)+2)=f(3x+2)=f(2x+1), as h is a multiple of L/3 modulo L. Every residue is 2x+1, so L/3 is a period. Remove every factor 3. We are left with L prime to 6.

On Z/L let A(x)=2x and B(x)=(3x+1)/2. Both are permutations and f is invariant under both and their inverses. The two orders A B and B A differ by translation by 1/2:
A B(x)=3x+1, B A(x)=3x+1/2.
Since B A is onto, f is invariant under translation by 1/2, a generator of Z/L. Thus f is constant. The identical argument applies to the shortcut signed minus rail g_-(2x+1)=3x+1: the affine translations differ by -1/2 instead.

## Finite quotient consequence
For any homomorphism pi:A(C5)→finite group K, act on the right cosets of pi(H). Define f(N)=1 iff pi(a_1^N a_4 a_1^-N) belongs to pi(H). This is periodic with period ord(pi(a_1)). The source's coset proof gives the *same exact* equivalence on this finite coset action: the two line-speed relations and the marked step carry the base-line point N to g(N) by a_3 a_0^(-i), and a_4 commutes with both a_3 and a_0. Fixedness by a_4 is consequently invariant under each step in both directions; the halt generator makes f(1)=1. Thus f≡1. Every such word belongs to every finite-image preimage of pi(H).

But a_4 itself corresponds to N=0 and is not in H, by the source's full infinite model. Hence H is not closed in the profinite topology (not subgroup separable), unconditionally. Even a finite quotient chosen specifically to separate the zero seed cannot do so. More generally all integer seeds, including negative periodic cycles not reaching 1, are invisible to finite quotient membership. This is not a statement about positive integer descent, nor does it rule out finite certificates with additional nonperiodic information.

## Quantitative finite-residue control
For modulus L prime to 6 the undirected graph joining x to A(x),B(x) is connected. A translation by 1/2 is realized by four edges: take y=B A(x), undo B and A, then apply B and A in the opposite order. Translation by 1 follows by conjugating this path with A (at most six edges); hence any residue j has a path from 0 of length at most 7 ceil(log2 L), by binary doubling and adding 1. This is an explicit finite-residue path, not an actual directed Collatz orbit. If a Boolean label has violation rates e_A,e_B on the two generators under uniform residues, its translation-by-1/2 violation rate is at most 2(e_A+e_B) by the four-edge path and uniformity of permutation translates. Any nonconstant binary cycle label has at least two translation boundaries, so e_A+e_B>=1/L. Approximate invariance is possible with decreasing error; the exact saturation theorem distinguishes it from genuine equality.

## Archive connections
- [Witt tame blindness and wild mark](https://github.com/eliottcassidy2000/math/blob/a7baaa89bf4a66051553a279a289ac733bcd223d/05-knowledge/results/kaczynski_witt_tate_tame_blindness_and_wild_probe_20261214.md): finite quotient model can erase the decisive global mark even when the ambient group is residually finite.
- [Collatz seed-marked floor census](https://github.com/eliottcassidy2000/math/commit/1c041b33fda8df6a7ac97d0392caf7ace0783e8c): retaining the original integer seed and its first descent is strictly stronger than a finite periodic address.
- [Riesel/Mondrian split torus knot elliptic tournament](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/research/euclid-riesel-mondrian-split-torus-knot-elliptic-tournament.md): the pentagonal commuting-cycle chart carries an exact arithmetic orbit read, but no finite torus quotient can reproduce the full label.
This extends the earlier finite-quotient obstruction for the two-relator family: here finite ambiguity occurs in a particular subgroup's membership, not because the whole ambient RAAG has trivial finite images.
