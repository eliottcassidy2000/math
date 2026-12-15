# Exact elimination for the four-face first-digit problem

Use the four named phases and projected equations from [the degree-60 obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/80cebbd490f732cb9bcacb404a2a49802a96d4be/notes/project11-degree60-four-faces-no-common-witt-line.md). This note identifies all missing directions of the projected **linear** comparison, not just one functional detecting the actual packet.

On K=F5[y]/(y^5−y−1), write σy=y+1, δ=σ−1. For arbitrary projected forcing terms a,b, the equations are
```
δ(2+3δ)u − δ²v = a,
δ(1+2δ+4δ²)u − δ²(3+δ)v = b.
```
Put A=2+3δ, B=1+2δ+4δ². Both are units because δ is nilpotent. Row elimination gives the second condition δ³σ v=A b−B a. Thus the exact compatibility test is
```
a∈im δ,  A b−B a∈im δ³.
```
Necessity follows from the equations. Conversely choose v from the second condition, then solve δA u=a+δ²v, which is solvable by the first. For these fields δ strictly lowers polynomial degree with leading coefficient multiplied by the old degree, a unit through degree four. Therefore the image conditions read as **four independent coefficient tests**: the y⁴ coefficient of a must vanish, and the y²,y³,y⁴ coefficients of A b−B a must vanish. The change (a,b)↦(a,A b−B a) is invertible. The kernel is four-dimensional (three choices for v in ker δ³ and one for u in ker δ), so whenever repair is possible there are exactly 5⁴ solutions on the projected chart. For the actual packet the forcing term 1+3y² fails exactly one of these four tests. Separately normalizing every face would not expose it.

**Full-ambient qualification.** The projection is a necessary test for arbitrary corrections in the degree-60 ring. It is also sufficient for the original first-digit equations *if* the forcing is entirely in the degree-five module after dividing the first arm by the marked eigenvector: in that case the projected u and v can simply be embedded back into the same eigenblocks. The actual forcing meets that module hypothesis, because the fixed third axis cancels in all marked differences and the remaining errors are in degree five. A generic full-ambient forcing could have further obstructions in other conjugate channels. The result neither denies different diagrams nor produces a cross-prime section.

The Gilbreath comparison is the [named XOR syndrome](https://github.com/eliottcassidy2000/math/blob/e6d471164cae93e88806973a8e52628fb89eddaf/research/gilbreath_exact_global_binary_screen_by_pascal_syndrome_20261215.md): several individually compatible reads may require a specific linear functional of their common difference packet before a join is valid. That analogy does not prove the cap on the infinite prime tape.
