# An unknown common hexagon offset does not raise short-path repair cost

[Euler's relative hexagon theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/193eec2a2b0953b6ac6cdfb9400e91973baa34a5/abstract-concepts/finite-linear-space-relative-hexagon-lattice.md) replaces absolute perimeter information by differences and identifies the ambiguity on flags as a common offset plus vertex potentials killed by two. The offset is arbitrary, not restricted to thirds. Nevertheless, the [absolute phase repair budgets](https://github.com/eliottcassidy2000/math/blob/1a257bbce22c966559b819dfc9a57ecd0acadf75/research/heraclitus-heawood-projective-phase-fixed-all-error-erasure-budgets.md) remain sharp under this weaker input for direct flags and fixed length-two / length-three paths.

Suppose the baseline relative hexagon differences are trusted. Let A be any abelian coefficient group and A[2] its elements killed by 2. A difference between two compatible assignments has the form x(uv)=a+p_u+p_v, with p_u in A[2]. A path of length l from u to v reads
```
l a + p_u + p_v.
```
This presentation is not unique: an a in A[2] can be absorbed by adding it to the vertex potentials on one shore of the bipartite incidence graph. The measurements reconstruct the actual flag assignment, not this gauge choice.

For a bank consisting of length-two and length-three paths, form its endpoint multigraph, counting repeated observations as parallel edges. Let λ be its minimum nontrivial cut size and let N_2 be its number of length-two observations. Over A=Q/Z or R/Z, the minimum number of disagreements between two distinct compatible assignments is exactly
```
min(λ, N_2).
```
Over any coefficient group this is a uniform lower bound. Direct flag banks similarly have distance λ over the circle and at least λ uniformly.

## Why the extra offset needs no extra read

If a is killed by two, absorb it into the potentials on one shore. A nonconstant potential function changes at least the edges crossing one of its level-set cuts. Thus the number of disagreements is at least λ. For the opposite direction over the circle, put a half-unit potential on one side of a minimum cut and zero on the other.

If a is not killed by two, take its nonzero image in A/A[2]. At least one of its multiples by 2 or 3 is nonzero, since these integers are coprime. If the multiple by 2 is nonzero, **every** length-two observation changes, regardless of its two endpoint potentials. If the multiple by 2 is zero, the multiple by 3 is nonzero, so every length-three observation changes. Their number is at least λ: those paths, and only those, cross the cut separating the original incidence shores. This proves the lower bound without assuming A is finite or dividing by any integer. To attain the other upper bound N_2 over the circle, change the constant offset by one third and change no potentials. All length-three observations stay fixed and every length-two observation changes. For direct reads, an offset outside A[2] changes every observation, and the previous binary cut argument still applies.

In particular the same optimal fixed count vD for D=2t+e+1≥2 on a projective plane with v points, and the same optimal traversal count (2v+1)D for short paths with separate repeats, hold uniformly even if absolute hexagon information is discarded. Those constructions already achieve both λ≥D and N_2≥D. The corresponding costs at D=1 are 2v−1 and 4v−1. Lower bounds require only the binary phase on a circle and therefore also apply to any bank claimed to work for every modulus. If the chosen coefficient group lacks two-torsion, its individual optimum can of course be smaller.

The prior order-three phase had only three possible offset values; this version allows arbitrary offset and arbitrary report errors. In particular it does not assume that an error in a common reference was corrected. The hypothesis is trusted relative information, and the noise is in the supplemental observations. This is a finite reconstruction result, not a Hardy–Littlewood estimate.
