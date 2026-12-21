# Start the checkerboard relay one step earlier: the empty scalar slot

The [all-dimension scalar-slot theorem](euler-checkerboard-square-shore-uniform-complete-family.md) compares slots F2 and F4. One can start with **no slot**: for every d≥3, the three stages are
```
G(0) → G(F2) → G(F4), with the last group complete.
```
Each arrow doubles the order; G(0) has order 6·2^(3d+4)·|GL_d(2)|. This is a group theorem, not a construction of higher-dimensional contact lattices.

Let U be the binary plane, Y the d-dimensional binary space, L=GL(U)×GL(Y), and Z=(U⊗Y)⊕U. The 2-core of G(0) has elementary abelian shores U,Y and central Z; the bracket is [u,y]=(u⊗y,0). The same definition with a slot V=Y⊕B adds [u,(y,R)]=(u⊗y,Ru). The group is the semidirect product of this core by L with its natural action.

For the empty slot the commutator subgroup of the core is Z0=U⊗Y, **not** all of Z. In the core modulo Z the square-zero set is the union of the two shores, still intrinsic and distinguished by dimension 2 and d≥3. The kernel of L on U and its centralizer identify the two quotient factors. As in the scalar-slot case the induced shore maps give inner actions on both factors; remove those. Now the core automorphism fixes Z0 by the bracket, but could in principle act on Z/Z0 or add a homomorphism from Z/Z0 into Z0. The action it induces on Z must commute with L: the discrepancy in an L lift is a core element, hence trivial on Z. The second factor has fixed space exactly the last U, so no such addition is possible, and GL(U) has trivial linear centralizer on that U. Thus Z is fixed.

The remaining core maps are central shears. Modulo inner shears, the first C3 kills all invariants on the Y-source part (it fixes the source and has no fixed vector in Z). On the U-source part the tensor term modulo inner shears is (End U/<I>)⊗Y and has no invariants under GL(Y). Nothing has yet been quotiented out from the last U target, leaving (End U)^GL(U)=<I>. As before the kernel acting trivially on the core is inner, by averaging its central cocycle on the fixed-point-free normal C3. Hence at most one outer bit remains. The map sending u to u plus its copy in the last central U and fixing Y,Z,L realizes that bit. Adjoining it gives precisely the scalar slot <I>. The prior F2→F4 proof now gives the next doubling and completeness.

Both arguments distinguish an intrinsically *missing* commutator direction from an extra direction that is already inner, even though both are copies of the same U-module.
