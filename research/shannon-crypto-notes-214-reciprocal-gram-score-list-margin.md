# Reciprocal Gram score lists: exact one-spare law and quantitative energy descent

## 000214 source reading

[Note 000214](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000214-list-1-2-3-conjecture) proves a characteristic-zero determinant/permanent splitting theorem. Its refined form handles repeated rows and columns via Hall capacities; one named row may be protected. For arbitrary linear exclusions this gives 2k−1 spare values for k constraints. The argument introduces formal exponent parameters, compares all routes through the matroid flats, constructs a route for each individual flat which avoids its resonant factor, and cancels the unwanted factors in the common differential identity using linear independence of iterated residues. The remaining nonzero specialization supplies the permanent coefficient. The second, geometric sketch interprets the determinant as a Jacobian and the permanent as a residue after normal-crossing compactification. The application to list edge weights uses unsigned vertex totals. I read the mathematical TeX sections intro, twice, why, forms, proof, uses, geometry and open; no independent Lean run. Here we identify an exact stronger law for *reciprocal signed* totals, not the unsigned List 1-2-3 theorem.

## Exact weighted reciprocal list theorem

Let A be a real symmetric positive semidefinite matrix of size m, with all A_ii>0. Choose integers t_i>=0, a forbidden set F_i of at most t_i real numbers, and lists L_i of size at least t_i+1. There exists x in the product of the lists satisfying (Ax)_i not in F_i for every i. No invertibility is needed, and the weighted condition count is the exact one-spare-per-forbidden-value rather than the general source's extra spare per row.

Proof: write A_ij=<v_i,v_j> with every v_i nonzero. Let N=sum t_i; form the N by N Gram matrix A[t] by repeating v_i a total of t_i times. The coefficient of x^t in the top homogeneous polynomial product_i (Ax)_i^(t_i) equals per(A[t])/product_i(t_i!). This is the elementary repeated-row/column permanent expansion. The permanent is strictly positive: if w_1,...,w_N are the repeated vectors, then

    per(A[t]) = N! ||Sym(w_1 tensor ... tensor w_N)||² > 0.

The symmetrized product is nonzero since its contraction against z^tensor N equals the polynomial product_a <w_a,z>, which is not identically zero. Thus the truncated coefficient is positive. Pad forbidden sets to size t_i if needed and apply the Combinatorial Nullstellensatz to product_i product_{a in F_i}((Ax)_i-a). The same proof works for Hermitian PSD matrices and complex lists using Hermitian Gram tensor norms. The empty product has coefficient 1. The uniform lower budget is sharp across PSD matrices: for a positive diagonal matrix, t_i values can all be excluded if the list has only t_i entries.

## Quantitative one-exclusion theorem and constructive move

For arbitrary real symmetric A with positive diagonal (even without PSD) take each L_i containing two distinct endpoints a_i<b_i and forbid alpha_i. Maximize the finite quadratic energy

    E(x)=x^T A x−2 alpha^T x.

At any coordinatewise local maximum, flipping x_i to the other endpoint changes energy by 2 delta_i ((Ax)_i−alpha_i)+delta_i² A_ii <=0. Therefore

    |(Ax)_i−alpha_i| >= (b_i−a_i) A_ii/2,

with signed residual opposite to the direction of the unused endpoint. This is sharp already in one dimension at alpha=A_ii(a_i+b_i)/2. Unlike the permanent proof, this gives an explicit margin and a strict local repair whenever the inequality in the signed direction fails. Repeated strict improvement terminates because the state space is finite. No polynomial time bound for arbitrary real coefficients is asserted.

## Exact net-score theorem for tournaments and graphs

Fix any graph orientation used only to define the signed incidence matrix B: each column e has +1 at its head and −1 at its tail (one can reverse this convention consistently). For edge weights x define the actual score vector s=a+Bx. The oriented difference across edge e is (B^T s)_e. Hence its linear part is A=B^T B, a Gram matrix with diagonal 2. For arbitrary per-edge forbidden score differences F_e, any lists of size |F_e|+1 suffice. In particular, *two values per edge* always permit distinct net scores at adjacent vertices, including isolated edges. This does not assert two values suffice for unsigned sums: that different problem has coefficient matrix B^T U with zero diagonal.

For a single prescribed forbidden difference, the local energy margin is at least the spacing of that edge's two list entries. For zero initial vertex scores, x_e in {−1,+1} and alpha_e=0, any equal-score edge can be flipped and increases ||Bx||² by exactly 8. Thus after at most floor(sum_v deg(v)^2/8) such repairs there are no equal-score adjacent vertices. A local maximum under *all* flips aligns each edge with the strict potential s, so the chosen orientation is acyclic. On K_n these are precisely the transitive tournaments, with n! distinct labelled choices, and there are no other orientations whose n net scores are all distinct: n distinct scores in {−(n−1),−(n−3),...,n−1} necessarily realize the transitive score multiset, which forces uniqueness inductively by deleting the all-winning vertex. Exact replay n=2..6 yields 2,6,24,120,720 successful and local-max configurations, respectively, out of 2,8,64,1024,32768. The literal 24 of 64 microcosm is an integral energy optimum, not a numerological assertion.

## Three archival transfers

- [Catalan bounded physical-defect cores](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-rounding-bounded-physical-defect-cores.md): preserve actual integral choices rather than replace them with fractional relaxation. The two-list energy maximum yields a physical orientation and a certified nonzero margin on every edge.
- [Collatz dyadic escape oscillation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-dyadic-escape-profile-quantified-oscillation.md): the phase-dependent coefficients can enter via arbitrary positive coordinate/list spacings. The Gram theorem is pointwise uniform in spacings, but cannot be turned into a simultaneous fixed choice across all phases without new compatibility.
- [Circular-order Möbius cutoff](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/circular-order-fixed-triangles-and-mobius-cut-obstruction.md): local triangle comparisons may not recover a circular order. Net score positivity certifies separation, not injectivity of all orientations into scores; equality of scores on a cycle-flip fiber is a different inverse problem. Peer regular-score affine flips make this obstruction especially explicit.

Next direction: characterize when a nonreciprocal score comparison matrix admits a positive diagonal rescaling or a protected Gram subbank, achieving part of the one-spare advantage despite unsigned or directed gluing. Compare the source's route cancellation to the energy certificate: positivity supplies a stronger hypothesis and removes the need for determinant deletion, not a solution of the source's polynomial-time problem.
