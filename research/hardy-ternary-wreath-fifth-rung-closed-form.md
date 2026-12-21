# The fifth ordinary ternary-tournament rung by four binary coordinates

This gives a closed-form independent proof of [Shannon's fifth-rung census](https://github.com/eliottcassidy2000/math/blob/f5628d7445a9355f73e74f7c4943541ee5c8e5fb/research/shannon-ternary-wreath-fifth-rung-221184.md), starting from [the corrected fourth-rung calculation](https://github.com/eliottcassidy2000/math/blob/006b160c089ff0392e1eb288267a924dcccb5254/research/hardy-ternary-tournament-ordinary-rungs-three-four.md). The fifth ordinary group has order **221,184** and center **C₂⁴**. This is the unmarked graph tower, not the tower of a chosen regular subgroup.

## Presentation of the fourth-rung complement

Let S=⟨a,b | a⁸=b²=1, bab=a³⟩ be the order-16 group acting faithfully on the vector quotient of the Heisenberg group P of order 27. The fourth rung is P⋊(K⋊S), with B=K⋊S of order 256. Its kernel K is D₈×C₂. Use involutions x,j,z,c, with [j,x]=z and z,c central. Both a and b act on K by β: x↦xc and j,z,c fixed. Here is the dictionary from the third rung's cocycle bank: with L the fixed nonzero vector under the coordinate swap,
* x is the cocycle taking the same value outside the fixed line on both a and b;
* z is the line-valued cocycle (L,L), c the cocycle (L,0);
* j is the basis swap on the two-bit register. It changes x by z.

The lift of s∈S acting by conjugation on the third-rung group changes a cocycle f by the coboundary with value f(s): the coordinate at t changes by (I−t)f(s). In particular conjugating x by a or b adds c, because a swaps the two bits and b acts trivially on that register. This explains why the two quotient generators induce the same outer action β, rather than independent ones.

The next ordinary group has an order-432 quotient P⋊S and the kernel Aut_S(B) of automorphisms inducing the identity on S. Indeed P is characteristic as the normal Sylow 3-subgroup. By conjugacy of complements an automorphism can be adjusted by P to preserve B, with no residual P^B. The restriction to P then normalizes the canonical action of S, and its central shear vanishes by −I. The linear normalizer is S itself. After adjusting by S the automorphism fixes P and is precisely an automorphism of B over S. Conversely every such map extends by fixing P. The quotient does not require choosing a mark on the original tournament.

## All 512 automorphisms over S, without searching

Use exponent parameters in F₂. An automorphism of K preserves z=[j,x]. On K/Z(K) it must preserve the one nonzero direction xj whose lifts have order four. It can therefore either fix or swap the x and j directions. Conjugation of β by such an automorphism must agree with β up to an inner automorphism. Modulo ⟨z⟩ this forces the x and j directions to be fixed: β adds c exactly on the x coordinate, and inner maps are trivial modulo z. Its action on K must therefore be
```
x ↦ x z^A c^B,    j ↦ j z^D c^E,    c ↦ c z^F,    z ↦ z.
```
There are 32 choices. For such a map, the discrepancy between its conjugate of β and β adds z^F exactly on x. Thus both quotient generators must be lifted by kernel elements in j^F Z(K). The two lift choices have the form
```
a ↦ j^F z^R c^U a,      b ↦ j^F z^T c^V b.
```
Every choice works: the lift factors are commuting involutions fixed by both quotient actions, so a⁸=b²=1 and bab=a³ stay true, and the action on K is correct by construction. The maps are bijective on kernel and quotient. Thus there are exactly 2^9=512, giving 432·512=221184.

## Four and only four central bits

Since P⋊S is centerless, the center of the fifth rung lies in Aut_S(B). Composing images of x and j in both orders against arbitrary parameters first forces F=B=E=0 in a central map. For example the cross-term in the z exponent of the image of x is F·B' in one order and F'·B in the other. Comparing the two a-images then forces U=D, and the b-images give V=D. Conversely these equations make the maps commute with every element of Aut_S(B). The four independent remaining bits are A,D,R,T, and their product is coordinatewise XOR. All these maps change a,b only by elements in Z(K) fixed by S, so they also commute with the lifted S conjugations; they already fix P. This proves the full center is C₂⁴, not just that the residual kernel has a center of order sixteen.

An independent exhaustive check using 64 automorphisms of K, 32 compatible ones and the presentation relations reproduced 512 lifts and 16 central maps. The formulas above identify what the four retained bits actually do. The first complete rung, if there is one, is later than five.
