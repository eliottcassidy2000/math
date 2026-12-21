# The directed ternary cube has 77 full-symmetry Hamilton orbits

Combine the [Paley(27) minority cube census](shannon-paley27-minority-ternary-cube-hamiltonian-translation-orbits.md) with the automorphism action that permutes the three generator directions. The full directed graph automorphism group is F₃³ ⋊ S₃, of order 162. No automorphism with nonidentity direction permutation can fix a directed Hamilton cycle. Hence the 462 translation orbits form a free S₃-set. The full orbits split as follows:
```
translation stabilizer     cycles     full orbit size     full orbits
none                       11016                 162              68
all-ones line                 54                  54               1
coordinate-difference line   432                  54               8
total                      11502                                  77
```
In particular, the 54 simple-base lifts form a single orbit once coordinate directions are no longer named.

## Why the affine group is the whole group

Work in generator coordinates. A directed edge along e_i lies in a unique directed triangle, the coordinate i-line. At a vertex x, write ρ_x for the permutation of its outgoing directions under a graph automorphism. The triangle makes ρ_x(i)=ρ_(x+e_i)(i). For j≠i the two successors x+e_i and x+e_j have a unique common successor x+e_i+e_j; comparison of its two incoming edges shows ρ_x(i)=ρ_(x+e_j)(i). Thus each direction image is constant over the connected graph. Integrating the constant direction permutation yields precisely a coordinate permutation followed by a translation.

## Why no direction permutation can stabilize a Hamilton cycle

A stabilizer acts as a rotation of the directed cycle, so its order divides 27. A transposition of directions cannot arise since its order two divides the affine map's order. Suppose the affine map is x↦P x+a with P a 3-cycle. Its cube is translation by (sum a)(1,1,1), so its order divides 9. As a rotation of a 27-cycle it must move by a multiple of three steps. Each step advances the trace x₁+x₂+x₃ by one, hence sum a=0. But the trace-zero plane is exactly the image of I−P. So x↦Px+a has a fixed vertex. A nonidentity rotation of a directed Hamilton cycle cannot have a fixed vertex. This excludes the 3-cycle case as well. Stabilizers and orbit sizes then follow directly from the existing translation census.

## Uniform odd-prime version

The same proof applies to the directed Cartesian product of **p** copies of the directed p-cycle for any odd prime p. The full automorphism group is F_p^p ⋊ S_p. For p>3, rather than using triangles, use the unique directed p-cycle through a given edge: a closed length-p word has every generator count divisible by p, so all p steps must use that one generator. Distinct successors again have a unique common successor. A Hamilton stabilizer is a p-group, so a nonidentity direction permutation on p letters must be a p-cycle. Its affine lift has order at most p², and a rotation of the p^p-vertex cycle of order at most p² advances by a multiple of p (p≥3). The trace shift is zero, so the affine lift again has a fixed vertex. Consequently the action of S_p on translation orbits of directed Hamilton cycles is free for every such p. No count for the full Paley tournament or a general Chan–Pak claim follows.
