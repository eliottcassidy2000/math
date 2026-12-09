# 65 separates adding a cubic direction from splitting its Pythagorean orientation

This starts from the [65 tournament sockets](../65_odd_sockets_moore_doubling_20261130/README.md), the [27-word Berggren and Moore closure](../berggren_27_catalan_petersen_closure_20261208/README.md), and the [Fermat square-torus criterion](../fermat_square_torus_euler_seams_20261209/TORUS_COVERS.md). The proposed 2→3 link is best made as two different transitions in one explicit construction; they do not happen at the same integer.

## 1. The degree transition happens already at five

Given an odd N and a root \(r^2=-1\bmod N\), take two N-cycles on the same labels, with steps \(\pm1\) on one rail and \(\pm r\) on the other. Add the matching of equal labels. This is the standard generalized Petersen construction with a marked arithmetic orientation. A third edge arrives at each site: the matching connects two genuinely different continuation rules. For N=5, \(r=2\), these are the pentagon and pentagram, with the Petersen graph as their cubic closure. It has 10 vertices, diameter two, and is the degree-three Moore graph. The Moore radius-two budget \(1+3+6=10\) also makes it the only possible diameter-two Moore member *of this template*. It is nonplanar by the girth-five planar edge bound. The original five-cycle is planar and degree two.

There is only **one** primitive hypotenuse-5 triangle, \((3,4,5)\), and only one square-root pair \(\{\pm2\}\). Therefore the *second inequivalent* triangle orientation cannot be the definition of becoming degree three. What is literal is that the first rotation tilts one cycle into another rail, and closure at degree three picks out 5. This plays well with the classical contrast between odd degree-two Moore cycles at all odd lengths and the cubic Petersen exception ([Damerell](https://www.cambridge.org/core/journals/mathematical-proceedings-of-the-cambridge-philosophical-society/article/on-moore-graphs/7493026A705CB99FF75E46AE47FB06AA)), but the independent positive-angular-defect classification produces the five Platonic solids, not five Fermat primes.

## 2. The first *arithmetic* bifurcation is 65, and survives as unmarked graph geometry

Primitive Euclid parameters for a hypotenuse N are primitive Gaussian norm representations of N. This requires all its prime factors to be 1 mod 4, and the choices are one sign per distinct split prime, modulo simultaneous conjugation. Thus the first hypotenuse carrying a second orientation is \(5\cdot13=65\). The pairs \((1,8)\), \((4,7)\) yield triangles \((16,63,65),(33,56,65)\) and roots \(r=8,18\) of −1. They agree modulo 5 and are negatives modulo 13. The relative twist \(18/8\bmod65\) is 51: identity on the 5-primary chart and reflection on the 13-primary chart.

Both cubic graphs reduce to the identical unmarked Petersen graph modulo 5 and the identical unmarked pair of 13-rails modulo 13. Nevertheless they are not isomorphic, even after forgetting all marks:
\[
 \operatorname{oddgirth}G(65,8)=11,\qquad
 \operatorname{oddgirth}G(65,18)=13 .
\]
To see this, a closed walk has an even number of spokes, and its signed step sums \((a,b)\) on the two rails satisfy \(a+rb=0\bmod N\). For an odd mixed cycle, \((a,b)\ne0\) because the total numbers of rail steps would otherwise be even. It costs at least \(|a|+|b|+2\). In the Gaussian square lattice of the [torus criterion](../fermat_square_torus_euler_seams_20261209/TORUS_COVERS.md) the shortest \(\ell^1\) vector is the sum of the absolute Gaussian coordinates: 9 for \((1,8)\), 11 for \((4,7)\). In both cases it has both coordinates nonzero and odd total length. Follow its first-coordinate arc on one rail, cross, follow the second-coordinate arc on the other, and cross back; this is a simple odd cycle achieving the bound. The pure rail cycles have length 65. This proves the claim. Both graphs have the same smaller unmarked quotients; to reconstruct which 65-graph one must keep the **relative sign across the two quotients**. The Petersen graph's 10 pair addresses meanwhile still encode the comparisons of a five-vertex tournament with disjointness as adjacency, as in the earlier atlas; we are not identifying its edges with Hamilton counts.

## 3. What this selects on the Fermat ladder

For \(n\ge1\), the condition “exactly one primitive orientation” picks out **exactly the prime rungs**, because a Fermat number is never a proper prime power. \(F_0=3\) is the exceptional starting triangle (no Gaussian orientation), not another norm certificate. This selects the four currently known orientable Fermat primes after the initial triangle, but would also select any future example. The theorem at five is the cubic Moore closure, while the theorem at 65 is the first competing gluing in the full integer geometry. \(F_5\) is the first such competing gluing on the Fermat subsequence. No cutoff ruling out later Fermat primes follows.

In the user's broader vocabulary, local flats can persist under the larger cover while the relative orientation has changed. The square-sum and Collatz companions make this statement transportable to actual integer walks. The [Hadwiger–Nelson TREE(3) work](https://github.com/elliotglazer/hadwiger-nelson-tree3/) addresses extraction of a chromatic witness; neither the ternary Berggren tree nor these arithmetic cycle covers amount to such a witness.

## Actual two-direction extensions

[Square-sum folds](SQUARE_SUM_FOLDS.md) proves a common 49-site reader for both actual paths, with 81 and 64 traversals and opposite terminal ports, then repeats that exact chart at infinitely many Pell heights. The ternary and binary block reversals also distinguish which phase is lost; the binary fold has a six-bit address dictionary into the 65-path tournament.

[Collatz reflections](COLLATZ_REFLECTIONS.md) computes the two shortest nine-step contracting programs inducing the 49-reflections. A whole prescribed finite itinerary can be carried by the same positive lift of the starter 65→49, and projected returns never imply integer returns. [Replay](replay.js) checks the 65 graphs (diameters 9 and 8), paths and Pell folds, and a complete 98-packet quotient lap from a 268-digit positive integer down to a 143-digit integer.
