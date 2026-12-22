# Universal Kummer character family: a generic no-rational-second-torsion barrier

Extends Parmenides's displacement-shear criterion for rationality of the second 2-torsion, in the **universal independent branch configuration**, not its one-parameter star specialization. The geometric simplex-monodromy character decomposition is as in [the all-rank kernel proof](https://github.com/eliottcassidy2000/math/blob/d50c6bc2faad2fd30496ff88a305191c0174a329/research/gauss-simplex-kummer-all-rank-character-kernel-antipodal-face-smith.md).

Let k>=3 finite branch labels be distinct independent variables (one may be fixed at 0), and infinity the last label. Work over the complex rational function field of this configuration. A is the product of all positive-genus hyperelliptic character quotients, with their product principal polarization. Its 2-torsion V is the direct sum of symplectic blocks V_S indexed by even branch sets S of size>=4: equivalently finite support T=S minus infinity with |T|>=3 (parity decides whether infinity is present). Every V_S is the even-subset space of S modulo its full set, with pairing given by intersection mod2. Thus all A[2] is rational.

**Theorem.** In this generic family, no nonzero isotropic subspace of V is invariant under all mod-4 displacement operators (Galois action on A[4] written 1+2M_sigma). In particular although every first Lagrangian L⊂A[2] gives a rationally defined quotient B=A/L, **no** such quotient has all of B[2] rational over this generic branch field. The analogous arithmetic statement for a specialized star is not implied. The second-stage descent problem is weaker than requiring all B[2] rational.

## Named collision operators

Loop around a single finite collision i,j in the base configuration. If a character's branch set contains both i,j, the corresponding local double-cover degeneration has smoothing parameter proportional to (a_i-a_j)^2 (after completing the square in (x-a_i)(x-a_j)). Hence this pure collision loop acts on homology by the square of the Dehn twist about the vanishing cycle δ_ij, whose reduction mod2 is the branch-pair class {i,j}. The mod4 displacement is N_ij(w)=<w,δ_ij>δ_ij. If the branch set does not contain both labels, that quotient family remains smooth through the collision; its local monodromy is identity. Thus the universal mod4 image contains simultaneous operators N_ij with precisely this blockwise prescription. These finite geometric monodromies act on torsion over the function field. Working over C avoids a separate cyclotomic action. This is an elementary Picard-Lefschetz/shear calculation, not an assumption of independent images on the factors.

On an active triple of distinct labels, the pair classes δ_ij,δ_jk have pairing one. Thus N_ij N_jk is a rank-one idempotent, and N_ij N_jl N_ij=N_ij whenever i,j,l all belong to the block, zero otherwise.

## Recover each hidden character block by multiplication, not by marginal counts

Fix distinct finite i,j,k. For any finite set T containing those three, form
```
P_T=N_ij N_jl1 N_ij ... N_jls N_ij N_jk
```
where l1,...,ls enumerate T\{i,j,k}. The expression for no additional labels is N_ij N_jk. Blockwise P_T is the same rank-one projection N_ij N_jk on every quotient whose finite support contains T, zero elsewhere. All these projections preserve any subspace invariant under the actual displacement operators.

For a prescribed finite support T0 containing i,j,k, sum P_(T0∪U) over all U contained in the complement of T0 among finite labels, in F2. On a block with finite support T' containing T0, the sum has coefficient 2^|T'\T0| mod2. It is one exactly at T'=T0. Thus it isolates the *actual individual character block* despite the correlated collision monodromies. No assumption about a direct product Galois image is used.

Suppose an invariant subspace contains a vector with a nonzero component in a block T0. The finite pair classes span that block even if infinity is included: an even subset involving infinity may be replaced by its complement. Hence some finite pair j,k pairs nontrivially with the component. Choose i∈T0 distinct from them. The isolated P sends the vector to the nonzero isolated pair class δ_ij. Applying the N operators for pairs sharing one label generates all pair classes in that same block (their edge-incidence graph is connected). The subspace therefore contains the entire symplectic block. This is impossible for an isotropic subspace. Applying Parmenides's exact rationality test M_sigma(L)⊂L gives the claimed obstruction to full rational B[2].

## First diagonal constraint of the second-Lagrangian shear test

The universal shear forms B_ij(w,z)=<N_ij w,z> have diagonal linear functionals l_ij(w)=sum_{S containing i,j}<w_S,δ_ij,S>. Their rank is exactly C(k,2)-1. Indeed a linear dependency with coefficients c_ij, restricted to each finite-support triple (a genus-one quotient), forces c_ij=c_ik=c_jk, since its three nonzero pair classes have their unique relation of sum zero. Thus all coefficients are equal. Conversely the sum of all pair classes within each finite support vanishes: if its size is odd every label has even multiplicity, while if its size is even the full branch set occurs and is zero in even-subset coordinates. Hence precisely the all-ones dependency remains.

At k=5, dim V=34 and these ten collision forms impose nine independent diagonal constraints; a second Lagrangian projecting to W inside the first L must have W in this 25-dimensional common diagonal kernel, and must in addition annihilate off-diagonal shear restrictions. This is a concrete universal arithmetic mark, not yet a count of Galois-stable chains, and not the specialization to the star where collision parameters are related.

Three archive lenses: [June spacetime pure-braid tension](https://github.com/eliottcassidy2000/math/commit/26f9b781ddb930693e1e902cc3807e28e868cc0a) retains named collision loops; [Stokes-wall Picard-Lefschetz reduction](https://github.com/eliottcassidy2000/math/commit/6d1a06e298f0d4ca7bb8ec51888601934bccaa32) distinguishes the actual vanishing cycle from formal sign counts; [full transvection-sector survival](https://github.com/eliottcassidy2000/math/commit/a0d08a59c9003a0c59fbba3089ca9417dffcd718) suggests recovering blocks by products of compatible generators. This is a generic characteristic-zero torsion-field statement, not a global absolute shtuka theorem.
