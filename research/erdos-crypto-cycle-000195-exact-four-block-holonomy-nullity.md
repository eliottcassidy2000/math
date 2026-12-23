# Exact four-block holonomy nullity, including weak shores

Cycle 39/223. [Source 195](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000195-lueck-approximation-fails) obtains a 1024 upper bound on the nullity of the 64×64 degree-16 ring cover. The following gives an exact answer for every sheet permutation and every split size, even when a split is too small to interpolate.

## Theorem
Let U⊂F^X, V⊂F^Y be arbitrary linear spaces, dimensions a,b, with both coordinates partitioned into two shores X0,X1 and Y0,Y1. Put u_i=dim(U∩F^Xi), v_i=dim(V∩F^Yi), and u_c=a-u_0-u_1, v_c=b-v_0-v_1. Take s sheets. At every one of the four blocks of the grid, pair row-sheet to column-sheet by a fixed permutation; after relabeling sheets in each of the four shore groups, we can make three blocks identity and the fourth a permutation T. Let c be the number of cycles of T, including singletons. Require each row-sheet's values on Y to belong to V and each column-sheet's values on X to belong to U, with the sheet pairing just specified. The exact solution dimension over **every field** is

    ab s - u_c v_c (s-c).

In particular any connected s-sheet four-block ring cover of a 64×64 grid with degree ≤16 on every line and a 32+32 split has dimension exactly 289, not just ≤1024.

## Proof
Use E=F^X and sheet space H=F^s. Let P1 be the projection of E onto X1. Use the row-sheet coordinates, so row conditions make the array a member of E⊗V⊗H. Write V=V0⊕V1⊕Vc where V_i=V∩F^Yi and Vc is any complement. The restrictions of V0,Vc to Y0 have direct independent images, and the restrictions of V1,Vc to Y1 do too: an intersection implies a vector of Vc lies in V0+V1. The restriction of Vc to either shore is injective. Consequently the column constraints decouple into v0 copies of x∈U⊗H, v1 copies of Dx∈U⊗H, and vc copies of both x,Dx∈U⊗H, where D=I+P1⊗(T-I) is invertible. The first two families each have dimension as.

For the shared family write U=U0⊕U1⊕Uc. Modulo U, the map P1|U has kernel U0⊕U1: if P1u∈U then both shore projections lie in U. Its restriction to Uc is therefore injective into E/U. Hence the condition (D-I)x∈U⊗H is precisely the vanishing of (T-I) on each Uc coordinate, with no constraint on U0,U1. The shared family dimension is (u0+u1)s+uc dim ker(T-I). A vector fixed by a permutation is constant on its cycles, in any characteristic, so that dim ker(T-I)=c. Adding all three families proves the theorem.

For Reed–Solomon evaluations of dimension a on m distinct X points with split sizes m0,m1, the supported subspace U_i has dimension max(0,a-m_(1-i)): vanishing at distinct points gives independent linear conditions, or factor the vanishing polynomial explicitly. Similarly V. Thus u_c,v_c are explicit integers. If both shores in each direction have at least the relevant dimension, u_c=a,v_c=b, and the formula becomes ab c. On the source's connected cyclic ring c=1,a=b=17, so dimension 289. For unequal (weak) splits the surviving per-sheet rank can instead be positive: a=b=17, split 1+63 on X and Y gives u_c=v_c=1, dimension 288s+c. This quantifies exactly which information is lost when the small blocks cease to determine a line.

## Checks and boundaries
11,676 exact Gaussian-elimination checks over F2,F3,F5, all 2≤m,n≤p, all 1≤a≤m,1≤b≤n, all nontrivial two-way cuts, 1–3 sheets and identity, full cycle, plus transposition on 3. Used unknown row and column polynomial coefficients, one linear crossing equation per cell-sheet, and compared nullity against the displayed formula. The proof covers arbitrary fields and linear spaces, not merely polynomials. In the four-block normal cover the ratio tends to ab-u_c v_c on long cyclic covers; as the covers retain the small block loop relations, this is not a new residual-tower construction or a Lück counterexample.

## Three historic joins
- [Danielewski transverse arm-jet interpolation](https://github.com/eliottcassidy2000/math/commit/8bf3a46e292dbad74ba4569f5e8b85545071a02e): determine exactly which shore observations survive restriction instead of treating every row as fully read (the old Darboux proof candidate is not invoked as a theorem).
- [Lucas prime marked port holonomy](https://github.com/eliottcassidy2000/math/commit/4368e3847072d9a5d88ddb7d80470f9861c97b93): the relevant loop register is the actual transport; our permutation contributes its full invariant subspace rather than its order.
- [Session50 signed cell holonomy and marked growth](https://github.com/eliottcassidy2000/math/commit/c64539b8e471678ce487f80ee655cc8cbc60c882): retained alignments and the scalar projected count are different, just as local and shared tensor directions split here.
Peer Riemann's read-once certificate Hilbert product uses tensor degree and disjoint support; here overlapping shore restrictions give an exact correction to the naive tensor-product dimension. Pure linear algebra on finite covers, independent of cryptography.
