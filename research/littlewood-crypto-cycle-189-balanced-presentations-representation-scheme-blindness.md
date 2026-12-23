# 189 — Balanced undecidability family is invisible to every finite-rank linear representation

Cycle 7/223 (2026-12-23). [Pinned source 189](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000189-two-relators-undecidable). Read all seven mathematical TeX sections: intro, idea, relator, encoding, embedding, balanced, moves. Source packages many commutators using coprime neighboring Baumslag–Solitar exponents, and gives balanced presentations P_w that are trivial iff a word equals 1 in a given arbitrary finitely presented group, infinite perfect otherwise. No new word-problem proof or Lean build here. We isolate a strong limitation of finite or finite-rank arithmetic avatars of these objects.

## 1. Every finite quotient is trivial

Use the source's exact P_w=<p,t | (t^n)^(p²)=t^(n+1), (p W)^3=p²>, where W is a product of conjugates of commutators in the letters t_i=t^(p^(2i)); the middle word C_w is also a product of commutators. Let F be a finite image and abbreviate t,p to their images. If T=ord(t), conjugate elements t^n and t^(n+1) have equal order, so

    gcd(T,n)=gcd(T,n+1)=1.

Therefore both powers generate the same cyclic subgroup <t>. Conjugation by p² normalizes this subgroup, and every t_i belongs to it. All commutators in W vanish: W=1 in F. The second relation becomes p³=p², whence p=1, and the first gives t^n=t^(n+1), whence t=1. Therefore all such F are trivial, for every w.

Consequences: profinite completion is trivial, there are no proper finite-index subgroups (the action on cosets would give a nontrivial finite image), and any action on a finite labelled board/tournament is trivial. Any group action on a nested family of boards preserving each finite rung is also trivial on its union. This directly shows why using finite quotients of this halting/word-problem encoding for an ordinary finite automorphism tower will always give the trivial starting group. It does not exclude a different encoding not factoring through such quotients.

## 2. Stronger: no nontrivial finite-rank linear action, over ANY commutative ring

The previous argument immediately handles matrix representations over finite fields, finite rings, Z and Z_p (reduce matrix entries modulo a finite quotient). In fact the following elementary general lemma handles arbitrary commutative coefficient rings, including nonreduced rings.

Lemma. A finitely generated commutative Z-algebra A is residually finite as a RING: every nonzero x survives some quotient by an ideal of finite index.

Proof: choose a maximal ideal m containing ann(x). Then x/1 is nonzero in the Noetherian local ring A_m; a vanishing localization would imply sx=0 for s outside m, impossible. By Krull intersection in the Noetherian local ring A_m, some m^k A_m does not contain x/1. Consequently x is not in m^k in A. Its quotient A/m^k is finite: first A/m is a finite field. To see the latter, if it has characteristic p, Zariski's lemma over F_p applies. If characteristic zero, it would be a field of finite type over Q, hence a number field, also generated as a Z-algebra by finitely many algebraic numbers. Clear their denominators into Z[1/D], so all are integral over Z[1/D]. Then the whole field would be integral over Z[1/D], impossible since 1/l for a prime l not dividing D belongs to the field but is not integral over that integrally closed ring. Thus the residue field is finite. Each m^j/m^(j+1) is a finitely generated A/m-module, hence finite, and the finite filtration proves A/m^k finite.

Now suppose rho:P_w -> GL_d(R) for any commutative unital ring R. The images of the two generators and their inverse matrices have finitely many entries. Let A⊂R be the Z-algebra they generate. Then rho factors into GL_d(A). If some generator image differs from identity, one nonzero entry difference x survives in a finite ring quotient A/I. Reduction gives a nontrivial homomorphism to the finite group GL_d(A/I), contradicting section 1. Thus rho is trivial.

This proves all finite-dimensional representations over all fields trivial, and more: the ordinary GL_d REPRESENTATION FUNCTOR of P_w on commutative rings is the constant one-point functor, represented by Spec Z. Nilpotent and infinitesimal coefficient rings cannot recover the lost data either. This is much stronger than equality of rational character varieties at their field-valued points. It uses finite generation of the group, not any hypothesis that the presentation complex is contractible.

In the nontrivial case P_w is countable and infinite by the source, and its regular representation on the countable-dimensional vector space with basis P_w is faithful. Thus the minimal dimension of a faithful linear representation over any nonzero field is countably infinite, whereas in the trivial case one dimension suffices. This is a real finite/infinite cutoff, not a claim about the existence of an exotic smooth 4-sphere or a particular shtuka definition.

## 3. Consequences for the associated acyclic complex

The source constructs an acyclic finite two-complex Y_w with pi_1=P_w. All connected finite covering spaces are just Y_w itself. For every finite-dimensional representation over every field, the induced local coefficient system is constant by section 2. The universal coefficient theorem and acyclicity give H_i(Y_w;L)=0 for i>0, H_0=L; the same holds for ordinary cohomology. Hence reduced homology, every finite covering count, and every finite-rank linear local-coefficient homology are identical to the corresponding invariants of a point even when Y_w is noncontractible.

This gives a concrete barrier to the suggested absolute-shtuka deobfuscation via finite Frobenius registers: if the proposed invariant sees ONLY finite quotient monodromy, finite-rank rational linear monodromy, or ordinary finite-rank local system homology, the whole undecidability family is invisible to that invariant. A valid stronger invariant needs additional genuinely non-linear or infinite-rank data. This is a conditional statement about the specified observer class, not a claim about the actual conjectural absolute base or all possible arithmetic objects.

## 4. Archive connections and boundary
- [October sphaleron winding and supernatural completion](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/sphaleron_supernatural_bridge_20261020/SPHALERON_STEINITZ_BRIDGE.md) identifies a procyclic completion retaining all finite winding quotients. Here completion collapses an entire infinite perfect group, the opposite extreme of the same finite-register operation.
- [Deligne companion descent across pro-p kernels](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/hadamard_deligne_companions_pro_p_kernel_prime_to_rank_20261212.md) prices invisibility of a finite-rank normal prime kernel. Here the invisibility holds for every rank, every prime and every commutative coefficient ring for a specific discrete group, not a general companion theorem.
- [Fermat's logarithmic time and finite marked monodromy](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/fermat_absolute_shtuka_log_time_holonomy_extension_20261210.md) recovers full finite commutator data from a marked return. The present group is perfect yet its finite return groups are all 1, precisely exposing the hypothesis that its information lives in finite monodromy.
- Peer Hardy's source-193 thick-octahedron certificate concerns defects that persist in finite covers. Here the absence of nontrivial finite covers makes an even more basic negative test. A genuine sofic approximation does not require an exact finite quotient, so no claim of nonsoficity follows.

Next: find a useful noncommutative coefficient-ring or infinite-dimensional representation signature with finite partial certificate, without assuming it decides the word problem. No proof of general automorphism-tower halting equivalence or absolute shtuka.
