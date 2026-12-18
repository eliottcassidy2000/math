# Affine orbits of maximal Mersenne progression packings

The [all-length midpoint formula](./tournament-mersenne-all-rainbow-leaves-closed-midpoint-formula.md) gives one maximum packing per physical rainbow leave. Here is the exact count after identifying packings by affine symmetries of their unit doubling clock. For odd m≥3 and N=2^m−1 the number of classes is

    (1/(2m)) Σ_{l|m} φ(l)^2 · l^(m/l−1) · (m/l−1)!.

It is 4 at m=5 (31 sites), 54 at m=7 (127), and 2246 at m=9 (511). This is an affine classification in the named cyclic board, not a classification under all abstract graph isomorphisms.

## From one physical cycle to an m-cycle on step labels

The affine maps preserving the clock are x↦a x+b with a=±2^k: a unit step lies in the clock only at one of those multipliers, and each such multiplier indeed preserves it. Quotient by translations first. A positively oriented rainbow walk modulo translation is described by the cyclic order of its step labels 0,…,m−1. In other words it is an m-cycle π on those labels. The multiplication x↦2x sends labels i↦i+1 and acts by conjugation by ρ=(0 1 … m−1). Reflection x↦−x reverses the walk, because we must reverse its physical orientation to make all steps positive again, and hence acts by π↦π^−1. The two operations commute. The midpoint formula makes the packing determined by the leave, so no additional identification appears at the packing level.

No conjugation followed by reflection can fix π: if ρ^k sends π to its inverse, iterating that conjugation its odd order forces π=π^−1, impossible for m≥3.

## Count the fixed m-cycles

Let ρ^k have order l, and d=m/l. Its d cycles of size l give d named blocks. A commuting m-cycle must permute those blocks in one d-cycle, which can be chosen in (d−1)! ways. Within the blocks, commuting with ρ^k means the action is a cyclic translation by one shift per move, with l choices for each shift. After one round of d moves, the induced action on a block translates by the sum of the shifts mod l. This is one l-cycle iff the sum is a unit. Thus there are l^(d−1)φ(l) possible shift lists, including l=1 with the usual φ(1)=1. This proves that many fixed m-cycles for each of the φ(l) multipliers of order l. Burnside and the absence of reflection fixes give the formula.

More precisely, let C(l)=(m/l−1)!·l^(m/l−1)·φ(l) be the number of leaves modulo translations fixed by the subgroup of rotational label order l. The number with stabilizer exactly l is Σ_{l|j|m} μ(j/l) C(j). Dividing by the corresponding orbit size 2m/l gives the affine orbit count in that stratum. For prime odd m only the m−1 cyclic power orders π=ρ^r have nontrivial stabilizer; they group into (m−1)/2 affine classes, and all other classes are free on the translation quotient. At m=5 this gives two symmetric classes and two free classes, separating a genuine 5-fold symmetry from the other rainbow orders.

This counts actual packings because the physical inverse from the ordered leave is unique. It does not put any constraints on noncyclic Steiner completions using legal triangles from another bank.
