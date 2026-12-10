# A single primitive trace-free layer forces all late noncentral growth

Fermat, 2026-12-10. Explicit curved model. The unit-Frobenius correspondence converts finite-precision marked repair degree into the size of a compact matrix group's congruence quotients. Here the graded Lie bracket gives a sharp saturation criterion and leaves exactly the determinant as a source of oscillation.

Let O be the integer ring of a totally ramified K/Q_p with absolute ramification index e, residue F_p and uniformizer π. Let Γ⊂GL_r(O) be the compact image of the arithmetic representation (the same statements apply to a geometric image or joint image in an ambient matrix group). Set Γ_m=Γ∩(1+π^m M_r(O)) and D_m=|Γ/Γ_m|, the exact marked degree at precision m. Assume r≥2 and p does not divide r in the trace-free saturation statements.

**Result.** If at one sufficiently late residue class i modulo e with gcd(i,e)=1 the leading space includes sl_r(F_p), then Γ contains a deep principal congruence subgroup of SL_r(O). For every sufficiently large m,
    D_(m+1)/D_m = p^(r²−1+ε_m),
where ε_m∈{0,1} is the corresponding jump of the determinant image and is periodic modulo e. Conversely every binary e-periodic pattern ε is realized by a curved-model unit-Frobenius object obeying this saturation condition. In particular, a primitive *full* matrix layer forces at least e(r²−1)+1 independent p-adic directions; it cannot be an isolated full jump.

## 1. The actual logarithmic lattice, not just dimension counting

The compact closed subgroup theorem for p-adic analytic groups gives a Q_p-Lie subalgebra L⊂M_r(K) with Γ in a sufficiently small logarithm chart modeled by L. More precisely, for all sufficiently large m,
    log(Γ_m)=L∩π^m M_r(O).
Indeed local functoriality of Lie exponential identifies a neighborhood in Γ with a neighborhood in L inside the ambient logarithm chart; increasing m places both sufficiently close to zero. This is only a deep-level assertion, not a claim that the logarithm of the entire group is additive or is an O-module.

Write
    V_[m] = (π^(-m)(L∩π^m M_r(O))) mod π ⊂ M_r(F_p).
The leading coordinate of a group element agrees with that of its logarithm. Multiplication by p takes the lattice at m onto the lattice at m+e, and its effect on the leading space is multiplication by the residue of p/π^e, a nonzero scalar. Thus V_[m] is a well-defined stabilized e-periodic array of subspaces and the jump exponent at m is dim_Fp V_[m]. Summing over a full period yields dim_Qp L, since the product of the additive successive indices is the index of p times a Z_p-lattice in itself. This refines the periodic dimension statement: the entire stabilized profile consists of the actual initial forms of one matrix Lie algebra with its ambient ramification filtration.

## 2. Trace-free propagation and determinant control

Brackets in L give [V_i,V_j]⊂V_(i+j). More precisely the individual leading commutator is realized in the actual derived Lie space [L,L], not merely in L. This follows by choosing lifts at sufficiently high depths of the indicated residues and taking the matrix commutator; the coefficient at their sum is exactly the residue commutator. Linear combinations at the same depth realize its span.

The Lie algebra sl_r(F_p) is perfect under the stated assumptions. For r≥3, off-diagonal units are brackets [E_ik,E_kj] for three distinct indices, and diagonal differences are [E_ij,E_ji]. For r=2 the usual diagonal difference acts by ±2, invertible because p is odd. Hence if V_i contains sl_r, bracket propagation gives sl_r in each V_(ni) for n≥1; for n≥2 these spaces are already realized in [L,L]. Since i generates the cyclic set of residues, every residue, including i itself, occurs among n≥2. The derived Lie space is contained in sl_r(K) because traces of commutators vanish. Its late residue spaces therefore equal sl_r(F_p) at every residue, and the lattice dimension formula forces
    [L,L]=sl_r(K).
This proves saturation at the level of the actual characteristic-zero Lie algebra, not just bounds on dimensions. Exponentiating sufficiently deep elements of sl_r(K) gives precisely a deep principal congruence subgroup of SL_r(O) (use det exp X=exp tr X and injectivity of the deep scalar logarithm).

Since r is a unit, split
    L=sl_r(K) ⊕ D·I,     D={tr(X)/r : X∈L} ⊂ K
as filtered Q_p-spaces: the scalar projection preserves each π-depth. Thus every late layer is sl_r(F_p) plus at most one scalar line, and the binary contribution is the initial-form profile of D in the scalar field. Equivalently it is the congruence jump of det Γ. In fact det of a sufficiently deep open subgroup of Γ is open in det Γ (the quotient has finite index and its kernel is compact, so the image is closed and open). For sufficiently large m the determinant congruence lattice is therefore exactly the deep exponential of rD, so the claimed late jump law follows. The profinite arithmetic image can be infinite; no determinant beyond its own scalar congruence profile is needed to account for oscillation in this regime.

## 3. Sharp realization of every remaining binary profile

Fix any subset T⊂Z/e and choose one sufficiently deep exponent j_i≡i mod e for each i∈T. The scalar pro-p group
    C_T=exp(Σ_(i∈T) Z_p π^(j_i))
has one-dimensional leading layer on exactly the selected residues once their start depths are passed. This is because the valuations of distinct summands are in distinct residue classes, so they cannot cancel. Combine C_T·I with a deep principal SL_r(O) subgroup. The intersection is trivial at deep levels because the scalar rth power has invertible derivative, or directly by the exponential and p∤r. The resulting compact pro-p matrix group has exactly the announced trace-free-plus-binary profile. It is finitely generated: the deep SL_r group is p-adic analytic with an open uniform subgroup, and C_T is a finite-rank Z_p module.

Any such finitely generated pro-p group G is realized as a quotient of the arithmetic fundamental group with full geometric image. Choose independent negative primitive-ray Artin–Schreier classes for the finite Frattini quotient, then lift through the finite p-group quotients of G successively. Their refinements into central order-p steps lift by affine Artin–Schreier vanishing, as in the finite nonabelian case. The compatible quotient maps have geometric image surjecting to each finite p-group quotient by the Frattini test; compactness gives full image in the limit. The integral unit-Frobenius correspondence now gives a model object with the asserted growth. For T a singleton at a generator of Z/e, this achieves the sharp lower bound e(r²−1)+1 when one primitive layer is full.

References: [Dixon–du Sautoy–Mann–Segal, Analytic Pro-p Groups](https://www.sas.rochester.edu/mth/sites/doug-ravenel/otherpapers/ddsms.pdf) for the local Lie chart and closed subgroup theorem; [Stacks, affine Artin–Schreier sequence](https://stacks.math.columbia.edu/tag/0A3J). The saturation and realization are assertions about marked repair on the explicit curved model only.
