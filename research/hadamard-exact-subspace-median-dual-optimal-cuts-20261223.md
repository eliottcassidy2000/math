# Exact subspace medians, dual optimal cuts and skew matrix spaces
2026-12-23, Hadamard. Finite linear algebra.

Let M⊆Hom(X,Z) be a linear matrix space over a finite field. For A∈M put Γ_A={(x,Ax)}⊆X⊕Z, and use subspace distance d(H,K)=dim H+dim K−2dim(H∩K). Define Ψ(H)=E_{A∈M}d(H,Γ_A). Define the shrink cost
r_nc(M)=min{codim U+dim W: U⊆X,W⊆Z,MU⊆W}.
Here MU is the span of all A u.

**Exact median theorem.** min_H Ψ(H)=r_nc(M). There are unique least and greatest minimizing subspaces (under inclusion); both split into an X subspace and a Z subspace, and both give minimizing shrink pairs. Moreover every shear-invariant minimizing subspace splits. This strengthens the inequality r_nc≤2 E rank A to a geometry of all extremal common cuts.

Proof. For each fixed graph Γ, the intersection dimensions obey
dim((H+K)∩Γ)+dim((H∩K)∩Γ)≥dim(H∩Γ)+dim(K∩Γ).
Therefore Ψ is submodular, and the minimizers form a sublattice closed under sum and intersection. Taking all sums and intersections gives unique greatest and least minimizers. Each shear (x,z)↦(x,z+Ax) permutes the graphs and thus preserves the minimizers and fixes both extremal ones. Let H be any shear-invariant minimizer, U=H∩X,W=H∩Z. Then AU⊆W by subtracting the shear image of (u,0) from (u,0). The distance to every graph is constant by shear invariance, namely
Ψ(H)=d(H,X)=codim U+dim W+e,
where e=dim H−dim U−dim W≥0 is the dimension of the genuinely mixed quotient. On the other hand every feasible shrink pair U,W gives an invariant subspace U⊕W with constant distance exactly codim U+dim W. Thus min Ψ≤r_nc and the extremal invariant minimizer shows min Ψ≥r_nc+e≥r_nc. Equality forces e=0 for *every* invariant minimizer and proves the claim. Evaluating at H=X gives r_nc≤2E rank A; equality is attained for the two-matrix space {0,A} over F_2 for any A.

## Canonical dual cuts for self-adjoint or skew-adjoint banks
Assume Z=X* and M is closed under transpose (in particular a matrix space of alternating forms or symmetric forms). Define f(U)=dim U−dim MU, D=max_U f(U), and U_- and U_+ the least and greatest maximizers. Then
r_nc(M)=dim X−D,
U_+=(MU_-)^⊥, U_-=(MU_+)^⊥,
MU_+=(U_-)^⊥, MU_-=(U_+)^⊥.
In particular U_- is a common totally isotropic subspace for all forms in M, while U_+ is its canonical dual partner. No choice of a preferred basis or prime is needed.

Proof. For each U the cheapest admissible W is MU, giving the first formula. Since M(U+V)=MU+MV and M(U∩V)⊆MU∩MV, f is supermodular. The maximizers form a lattice and possess U_-,U_+. Write U^#=(MU)^⊥⊆X. Transpose closure gives M U^#⊆U^⊥ and consequently f(U^#)≥f(U); if U maximizes f, equality holds and M U^#=U^⊥. Thus # is an order reversing involution on the maximizing lattice. It exchanges the least and greatest maximizers, and inclusion U_-⊆U_-^# proves common total isotropy. This shows the maximum deficiency is achieved on a common isotropic band, not necessarily on an arbitrary largest kernel. All of these are canonical under simultaneous changes of coordinates preserving the bank.

A useful converse: if one needs to decide whether any positive shrink is possible, it suffices to search common isotropic subspaces U and test dim U>dim MU. Equal-dimensional left and right cuts are not required; for the full alternating 3×3 matrix space the optimum is 3, but forcing a single isotropic space on both shores costs at least 4. The missing dimension is intrinsic, not a coordinate error.

## Arbitrary finite symmetry action
More generally let a finite group act linearly on a vector space and let μ be any invariant probability distribution on its subspaces. Minimizers of E_K d(H,K) form a lattice, and the least and greatest are fixed by the action. If μ is a single orbit, the optimum is exactly the distance from an invariant median to any orbit representative. Hence one may impose full orbit symmetry without changing optimal mean distance, but an unmarked local optimum need not itself be invariant. The shear theorem above is an instance with a computable split penalty; the skew bank adds a duality, giving canonical smallest and largest optimal cuts.

This is a statement about finite matrix spaces and common subspace cuts. It does not extend a full inverse theorem for higher Gowers norms or establish absolute-shtuka existence.
