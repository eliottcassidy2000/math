# Three independent stretch aspects: honeycomb collision graphs and an exact triangle/pentagon split

The [two-aspect path theorem](https://github.com/eliottcassidy2000/math/blob/dccdd84cde8805c630817d5ba1e802a23d3f16a6/research/mondrian-two-aspect-collision-paths-and-exact-bank-repair.md) assigns one involution h→C/h to each aspect on the allowed heights of a fixed-area shape bank. Take three positive rational constants C₀,C₁,C₂ and assume g₁=C₁/C₀ and g₂=C₂/C₀ are **multiplicatively independent** (g₁^a g₂^b=1 only for a=b=0). Then the collision graph of every finite bank is planar and subcubic. On the full rational-height orbit, its odd girth is exactly classified: bipartite in a two-coset orbit; otherwise 3 in one parity class and 5 in the other three. A finite bank may omit the stated witness.

## The lattice chart and planarity

Let G=⟨g₁,g₂⟩ and pick an orbit representative h. Composition of aspect i with aspect 0 multiplies by g_i, so the full orbit is hG ∪ (C₀/h)G.

If the cosets are distinct, use a + sheet for h·g^n and a − sheet for (C₀/h)·g^n, with n∈Z². Edges join +n to −(e_i−n), where e₀=0,e₁=(1,0),e₂=(0,1). This is the ordinary honeycomb graph. To draw it, put +n at n₁v₁+n₂v₂ with v₁=(3/2,√3/2),v₂=(3/2,−√3/2), and −n at u−n₁v₁−n₂v₂ with u=(1,0). Its three edge vectors have length one and angles 120° apart.

If the cosets agree, write C₀/h²=g^b for b∈Z². The orbit lives on one sheet and the aspect edges are n↔b+e_i−n. Its bipartite double-sheet drawing is again a honeycomb: shift the − sheet by b₁v₁+b₂v₂ in the previous construction. Swapping the sheets at fixed n is now the planar half-turn about (u+b₁v₁+b₂v₂)/2. The actual graph is the quotient by that half-turn with fixed-edge loops discarded. The plane quotient is again a plane (translate the center to zero and use the complex squaring map). Distinct edge orbits cannot cross there, since any intersection lifts to an intersection of original edges. Consequently this orbit, and each finite height subgraph, is planar. No graph here is claimed to model arbitrary equal-area Mondrian tilings; it models shape collisions across three prescribed stretches only.

## Odd girth and literal integer examples

Changing representative h by a factor g^a changes b by an even vector. A triangle must use all three involutions because each aspect is a matching. Its closure equation is 2n=b+e_i−e_j+e_k with distinct i,j,k, so a triangle exists iff b≡(1,1) mod2. For b=(1,1) take the vertices (0,1),(1,1),(1,0). There is exactly one unordered triangle in that full orbit: the six ordered choices of distinct aspect labels are precisely the three starting sites and two directions of this cycle.

For the other parity classes, one can choose the base aspect so the new b is even (b≡e_i for one i), then translate to b=0. There are no triangles. A pentagon is given by
  (−1,1) → (1,0) → (0,0) → (0,1) → (1,−1) → (−1,1).
The consecutive vertex sums are e₂,e₁,e₂,e₁,0, as required. Hence odd girth is 5.

Both behaviors occur with the **same** three width stretch multipliers 1,2,3, because C_i equals tile area times its stretch multiplier when height is fixed. Tile area 6 with heights {2,3,6} gives a triangle (their pair products are 6,12,18). Tile area 36 with heights {9,12,6,18,4} gives the displayed induced pentagon (products 108,72,108,72,36); its five chord products are not 36,72,108. Every height is a divisor of its respective tile area. These are literal integer shape banks, not asserted tilings.

This gives a concrete square-versus-pentagon transfer to the [odd cycle and common prime-wheel obstructions](https://github.com/eliottcassidy2000/math/blob/fdd78d27b01e64b096295cc1d84502e1444828a3/research/rh-witt-two-prime-perfect-at-first-digit-sharp-pentagon.md): the extra local matching can create an odd cycle globally, but in the independent-aspect case the exact obstruction is the parity of a named lattice coset. If the ratios are multiplicatively dependent, the two-dimensional injection can fail and the planarity/odd-girth proof does not apply.
