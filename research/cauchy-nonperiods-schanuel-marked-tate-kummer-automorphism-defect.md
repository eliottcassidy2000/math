# Non-periods, Schanuel, and automorphism towers: a marked Tate–Kummer defect theorem

2026-12-22. Read Dave Goel, [Non-periods, v1](https://hexagonmath.org/pdf/2612.01765v1), in particular the modular-and-Tate group and orbit descent in §§3.2–3.3, the weight extremum in §4, the normalizer argument in §6, and the stated limits in §8. Its fractional-period and volume-degree conclusions use a cited period-orbit theorem plus geometric/realization inputs; the Lean scope explicitly treats several of these as hypotheses. The following is an independent algebraic-group deduction, not an independent verification of those arithmetic inputs or a proof of Schanuel.

## 1. Exact replacement for the primitive Tate section

Work over an algebraically closed field k of characteristic zero. Let H be a connected reductive group whose derived group D is simply connected, let T=H/D be its t-dimensional torus, and let φ:J→H be a surjective morphism of connected algebraic groups. Put K=ker φ and H'=J/K^0. The paper's Lemma 3.2 uses the special case t=1, and a lift of a primitive Tate cocharacter, to force connected kernel.

**Theorem (marked cocharacter defect).** Write N=X_*(T)≅Z^t. The abelianization T'=H'/H'_der is a torus, and its induced isogeny to T is specified by a full-rank sublattice L⊆N of finite index. There is an exact identification of algebraic groups

    H' ≅ H ×_T T'.

The geometric component group K/K^0 is finite abelian, with invariant factors those of N/L (as a group of geometric points this isomorphism uses choices of roots of unity). The character description is intrinsic. If available cocharacters of J have images in T with lattice M⊆N, then M⊆L. Thus the possible component groups are quotients of N/M. For full-rank M, Smith factors of M bound all the possible finite component groups and the index [N:M] bounds their orders. Conversely every finite-index L containing M is realizable by the indicated pullback, even with any specified target cocharacters whose projected vectors lie in L. Therefore the bound is sharp, including all intermediate sublattices.

**Proof.** The map H'→H is a central isogeny: its kernel is finite normal in the connected group H', hence central. The unipotent radical maps trivially and is connected, so is trivial. The induced map on derived groups is a central isogeny onto D, hence an isomorphism by simple connectedness. The map on connected abelian quotients is an isogeny T'→T. Consider the map H'→H×_T T' from the two projections. Its kernel belongs to H'_der and maps trivially to D, so it is trivial. Given a compatible pair (h,t'), choose h' with abelian image t'; the discrepancy hφ(h')^−1 is in D and has a unique preimage in H'_der, so the pair lifts. This proves the isomorphism in characteristic zero. Now the finite kernel equals the torus isogeny kernel, with the stated Smith factors. Every lifted cocharacter projects into L. Conversely start with T_L→T from L and form the pullback, connected since H→T has connected fibers and the torus T_L is connected. A specified cocharacter λ:G_m→H whose toral vector lies in L lifts as the pair of λ and its lifted torus cocharacter. QED.

### Exact Kummer extension of function fields

The map J→H' has geometrically connected and integral generic fiber. Consequently k(H') is algebraically closed in k(J) (relative to k(H)), and it is precisely the relative algebraic closure of k(H) in k(J), since k(H')/k(H) is finite.

Choose Smith bases for the torus isogeny with factors e_1|...|e_t. If s_i are the corresponding torus characters on H, the extension is

    k(H') = k(H)(s_1^(1/e_1),...,s_t^(1/e_t)).

Degree = product e_i, deck group = product μ_{e_i}. This is exact: it is the function field of the connected pullback. This supplies a sharp *finite* version of orbit descent when a primitive cocharacter section is missing.

In rank one, if all known Tate degrees are k_1,...,k_m, then the possible disconnectedness degree divides gcd(k_1,...,k_m); every divisor is attained by s=t^e. Goel's primitive degree one is the zero-defect special case. If one applies this to the paper's orbit method under its arithmetic hypotheses, an orbit function algebraic over the period base can only descend to this explicit finite Kummer extension when the primitive mark has been lost. It is not a new assertion that those roots occur as periods.

## 2. Schanuel sees rational rank; the marked descent sees the integral lattice

The old [Schanuel/totient atlas](https://github.com/eliottcassidy2000/math/commit/2cf7f5baae0332fbad1531d8a067aa7f306a64d8) uses an integral unit-triangular change from prime logs to Euler-factor logs. In that case both rational independence and integral saturation survive. In general these are different properties: M=2Z⊕3Z has full rational rank two, yet N/M=C_2×C_3≅C_6, whereas the unimodular lattice has no residue. Even under Schanuel, algebraic independence of the appropriate logarithms does not distinguish replacing an independent exponent basis by one of finite index. The marked cocharacter descent distinguishes them exactly.

Adding one new cocharacter vector v changes the defect by quotienting N/M by the cyclic subgroup generated by v modulo M. Its order shrinks by exactly ord(v mod M), for the *maximal* allowed defect. In the example adding (1,0) leaves C_3, while adding (1,1) kills both primes at once. The smallest number of arbitrary extra marks needed to kill a full-rank defect is the number of nontrivial Smith factors, by the elementary generator theorem for finite abelian groups. A rank-only or ordinary untethered group-tower read misses the positions of those marks.

The ordinary automorphism group of the geometric deck group is functorially determined by its abstract finite abelian type. In particular the C_6 and C_3 residues above both have next abstract Aut rung C_2, followed by the trivial group. The full marked lattice diagram distinguishes them immediately despite that merging. This is the same distinction as the earlier [marked dihedral tower](https://github.com/eliottcassidy2000/math/commit/8770564cf4ce089a65a702bc259e10c9d13ea945): iteration of abstract automorphism groups forgets a named structural arrow. We are not claiming a new ordinary finite-group halting encoding.

## 3. The modular group forgets weights modulo two, but its marked Hodge action does not

For precisely the abstract group in Goel's §3.2, write

    H_d = {(s,B_1,...,B_r): det B_i=s^{d_i}},  d_i>0.

Let ε_i=d_i mod 2, h=#odd d_i and e=r−h. The change B_i ↦ s^{−floor(d_i/2)} B_i is an algebraic group isomorphism H_d≅H_ε, over any field. Consequently every finite-field point group H_d(F_q), and **every ordinary abstract automorphism iterate of that point group**, is independent of the actual d_i apart from their parities. This conclusion uses no arithmetic period hypothesis.

Over algebraically closed characteristic zero, put l=1 if h=0, else 2. The product map from G_m×SL2^r is

    (t,(A_i)) ↦ (t^l,(t^(l d_i/2) A_i)).

It is surjective. Its kernel is trivial if h=0, and otherwise is generated by (−1,((-I)^{ε_i})_i). The parameters are integral by choice of l. The connected center is the image of the G_m factor, embedded injectively, and the derived group is SL2^r. Their multiplication gives all of H_d. Thus every algebraic automorphism is determined by its restrictions to the connected center and to the derived group; these two characteristic factors admit no extra intermixing, and the restrictions descend exactly when they preserve the displayed central kernel. The first algebraic automorphism group is therefore

    Aut_alg(H_d) ≅ C2 × [PGL2^r ⋊ (S_h × S_e)].

Here C2 inverts the connected central torus; S_h and S_e permute the two parity banks. The formula uses that the algebraic automorphisms of SL2 over an algebraically closed field of characteristic zero are inner up to conjugation in PGL2. For r=0 this reduces to Aut_alg(G_m)=C2. For odd finite q one additionally has |Z(H_d(F_q))|=(q−1)2^r when h=0, and (q−1)2^(r−1) when h>0, since s must be a square in the latter case.

Now retain the Tate character s and the actual Hodge cocharacter

    μ_d(t) = (t, (diag(1,t^{d_i}))_i).

Its projection in the i-th adjoint PGL2 has root weight difference d_i, up to sign. A Tate-preserving group automorphism may preserve μ_d up to inner conjugacy only if its permutation preserves every positive integer d_i, not merely its parity. Conversely such permutations and all inner automorphisms do preserve its conjugacy class. If m_w is the multiplicity of weight difference w, the exact marked automorphism group (preserving the conjugacy class of μ_d and fixing the Tate character) is

    PGL2^r ⋊ product_w S_{m_w}.

If μ_d itself is fixed pointwise, replace PGL2^r by the product of its diagonal tori. For the converse direction, equality of the Tate and adjoint images determines the cocharacter: their remaining difference lands in a finite central subgroup and a connected torus cannot map nontrivially into it. The full weights are therefore recoverable up to permutation from the marked algebraic group, while any unmarked finite-field tower sees only parity.

This also explains **why the paper needs Hodge–Tate extremal weights in addition to the group and orbit**: the group skeleton alone cannot distinguish d=1 from d=11, but their weight differences and the asserted modular-volume grading are different. The formulas establish the algebraic mechanism, not the arithmetic claim that period matrices are generic or have the asserted exact Wan degrees.

## 4. Three fresh archive splices

- [July S138 Vieta/Schanuel and prime-log rank](https://github.com/eliottcassidy2000/math/commit/36c37e9666b2c6ba0646499c5e7bb7be1de744c4) uses prime factorization to obtain rational log independence; the new finite Tate defect isolates exactly the lattice-index datum that rational rank cannot certify.
- [Marked dihedral wedge automorphism-tower limit](https://github.com/eliottcassidy2000/math/commit/8770564cf4ce089a65a702bc259e10c9d13ea945) keeps the canonical inclusion rather than merely the abstract group class. Here two equal unmarked modular group towers have different cocharacter weights, and finite Kummer residue towers can merge even before the marked deficit disappears.
- [December exact one-long-rail center/abelianization receipts](https://github.com/eliottcassidy2000/math/commit/a1a933b0e26b68c74d0ac66655eef915b7d8d4a2) distinguishes diagram-only automorphisms from actual extra recognition of a center component. Here marking the Hodge cocharacter reduces parity-bank permutations to exact-weight permutations, and the derived/torus pullback computes the residual finite deck subgroup.

The Schanuel conjecture, the arithmetic hypotheses behind the period preprint and finite-seed general automorphism-tower encoding remain separate open or unaudited topics. The complete deductions above concern algebraic groups, their marked cocharacters, and ordinary automorphism towers of explicitly isomorphic finite point groups.
