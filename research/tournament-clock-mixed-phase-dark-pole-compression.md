# Mixed-phase dark poles compress to two marks per residue class

The [repeated-phase transfer](./tournament-clock-periodic-dark-poles-repeated-off-grid-phase.md) retains outer intervals for a single off-grid class. With any collection of phases, the whole dark spectrum can still be read from at most **two marks per residue class modulo the material period**. There is also a correction to the proposed length-three repetition example: its surviving pole repeats after **nine** sites, not three.

## Compression with the actual anchor solution

Let the positive masses be p-periodic on a path of Dirichlet length N. Include the two exterior endpoints 0,N with the free-mark set S. For any parameter λ, let x be the full recurrence solution starting at x₀=0,x₁=1. Darkness is exactly x_s=0 for all s∈S. For each phase a represented in S choose its earliest mark j_a. If it has additional marks define
```
 h_a = gcd{(j−j_a)/p : j∈S, j>j_a, j≡a (mod p)}.
```
Retain j_a and replace every later mark of that phase by the **single synthetic mark** j_a+p h_a. Singleton phases need just their anchor.

Indeed, conditional on x_(j_a)=0, the next recurrence value cannot vanish. Writing M_a for the period transfer on the state (x_(j_a+1),x_(j_a)), the zeros at every later mark of that phase are the vanishing of (M_a^h)₂₁ for the respective period distances h. The common trace Δ is independent of the phase because the period products are cyclic conjugates. Cayley–Hamilton gives (M_a^h)₂₁=(M_a)₂₁ U_(h−1)(Δ/2), so the common zero condition is exactly the h_a test, including the case (M_a)₂₁=0. Applying this independently to each anchored phase proves the equivalence. The synthetic mark is within the span of the old marks. An original N or interior mark may disappear from the reduced list, but its vanishing is still imposed by equivalence on the same full reference solution.

In the band |Δ|<2, no real M_a can have (M_a)₂₁=0: a real triangular determinant-one matrix has |trace|≥2. Consequently all repeated classes share just one Chebyshev condition, with the gcd of their h_a values, in addition to their anchors. Outside that band (including the edges), no U_(h−1)(Δ/2) vanishes. If any phase repeats, darkness then aligns the solution with a Floquet eigenvector at its anchor. By transfer conjugacy the same is true at every mark; any additional marked phase must have its own triangular monodromy (M_a)₂₁=0. Thus repeated marks distinguish two mechanisms: a rational band rotation common to all phases, or a genuine boundary-aligned Floquet line.

## Correct period-three continuation

Use mass profile (1,1,1/2) beginning at site 1, with diagonal 2 and coupling 1. The prior length-7 example with mark 2 genuinely has λ=2 dark. But between marks 2 and 5, the interior masses are (1/2,1), and the characteristic polynomial is
```
 (2−λ/2)(2−λ)−1 = λ²/2−3λ+3.
```
Its roots are 3±√3, not 2 and 4. Since the initial interval [0,2] forces λ=2, adding a mark at 5 already gives **no** dark pole.

At λ=2 the actual three-step transfer beginning at site 1 has trace −1 (it is −T_1, with T_1=[[1,−1],[1,0]]). It has order three, so every phase transfer repeats the entire state after **nine physical sites**. Hence for any q≥0 the corrected family
```
 N = 7+9q,   marks 2,11,…,2+9q
```
has exactly one dark pole λ=2: all marks and the right endpoint repeat the original zero states, and the left interval has no other eigenvalue. Its ordinary positional gcd is one. The same reference solution has zeros at phases represented by positions 0,2,7 modulo 9; adding any of those true interior zeros gives a multiple-phase example without changing the pole. This repetition is a finite-order band effect, not an arbitrary phase-3 shortcut.
