# Affine mixed-depth repair by quotient-surjection moments

The [zero-coset chain](./absolute-shtuka-nested-smith-mixed-depth-zero-coset-recursion.md) forgets the named future centers only when they vanish in their depth quotients. The [subgroup formula](./absolute-shtuka-nested-lattice-completion-obstruction-module.md) retains all centers, but inverts over the deep module's subgroups. For the **abstract quotient type**, there is a different exact calculation: invert over types, and put the marks into one simultaneous Smith calculation per target residue subspace. Both depths and deep invariant factors may vary.

Let M be a finite DVR module, residue size q. Sample independent v_j uniform in c_j+π^(b_j)M, and put Q=M/<v_j>. For any finite target module T, define

    F(T) = E[#Surj_R(Q,T)],
    S(T) = #{f:M↠T : f(c_j)∈π^(b_j)T for all j}.

Then exactly

    F(T) = S(T) / ∏_j |π^(b_j)T|.

Indeed each surjection f takes the j-th affine coset onto f(c_j)+π^(b_j)T with equal fiber sizes. It kills that generator with probability zero if the center misses π^(b_j)T, or 1/|π^(b_j)T| otherwise. A map killing every generator factors uniquely through Q. The powers in the denominator belong to the *target*.

## Counting the marked surjections by one residue layer

For U≤T/πT let T_U be its inverse image in T. Define the finite-module map

    L_U : Hom_R(M,T_U) → ⊕_j T/π^(b_j)T,
    f ↦ ( f(c_j) mod π^(b_j)T )_j.

If d=codim(U), then

    S(T) = Σ_U (−1)^d q^(d(d−1)/2) |ker L_U|.

All the kernel sizes are ordinary linear Smith counts. In particular one can choose cyclic coordinates for M, use T_U[π^a] for the possible image of a generator of order π^a, and assemble the simultaneous equations with the center coordinates as coefficients. The codomain still uses π^(b_j)T, **not** π^(b_j)T_U. This distinction matters even for a proper residue subspace. The formula is residue-subspace Möbius inversion: the image of f generates T iff it surjects onto T/πT, and the coefficient of any proper residue image is zero. This counts only residue subspaces of the *test target* and does not enumerate independent deep submodules.

Finally enumerate the possible Smith types A of quotients of M in descending order of length. Equal-length surjections are isomorphisms, so

    Pr(Q≅T) = [F(T) − Σ_(length(A)>length(T)) Pr(Q≅A) #Surj_R(A,T)] / |Aut_R(T)|.

The numerator subtraction is exact, including for T=0. This determines the whole locking-cost law length(M)−length(Q), with an explicitly marked linear calculation followed by unmarked type inversion. No polynomial runtime bound or arithmetic Frobenius claim is made. This does not determine partial-quota prices when they need the embedding of the residual kernel in the weak module rather than the abstract quotient alone.

## Check that marks survive

Over M=F_q², sample one unrestricted column, then take one deterministic column c (depth 1). If c=0 the quotient is F_q² with probability q⁻², and F_q otherwise. If c≠0 the quotient is F_q with probability q⁻¹ and zero otherwise. For T=F_q the moments are respectively (q²−1)/q and (q−1)/q: in the first case every nonzero linear functional is permitted, and in the second only the nonzero ones vanishing on c are permitted. Thus the same starting type and depths give distinct laws; the named center is preserved by the linear constraints in S(T), without following the quotient center dynamically.

The same mark-vs-summary distinction appeared in the [octal read-bank lock](./gilbreath-wrong-sign-octal-lock-and-twelve.md): compress the summaries only after imposing the named joint constraints.
