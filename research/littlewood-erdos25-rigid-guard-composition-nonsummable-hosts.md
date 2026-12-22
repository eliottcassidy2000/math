# Erdős #25: compositional multiplicity rigidity through nonsummable but rigid guards

**Restricted arithmetic theorem.** This extends [Cauchy's summable row surgery](https://github.com/eliottcassidy2000/math/blob/bf02caf96288d73150c27521d8aff195f0eecdb2/research/cauchy-erdos25-local-width-summable-exception-surgery.md), [Nemenyi's summable activated hosts](https://github.com/eliottcassidy2000/math/blob/1338c46b094517923e5ebcc92af28dc6e351d47f/research/nemenyi-erdos25-summable-activated-hosts-dense-nonintegrable-width.md), and [the virtual envelope viewpoint](https://github.com/eliottcassidy2000/math/blob/61df6ec63ca13772eac77f4d235a13ede447db57/research/fermat_erdos25_virtual_envelope_criterion_dense_thin_separation_20261213.md). A host bank need not have summable Haar price or finite multiplicity everywhere.

## Composition theorem

Say a named family has rigidity if every harmonic joint limit of activated count and profinite location equals the Haar law of its unactivated count and location. Partition the physical rows into countably many blocks J_j; each block has rigidity. For each block choose a guard cylinder A_j of period g_j such that every physical row in J_j lies in A_j and its activation time is at least g_j. The guard family, activated at its own periods, also has rigidity. Let G(x)=Σ_j1[A_j](x) and W(x)=Σ_i1[C_i](x). Require only
    G<∞ Haar-a.e. on {W<∞}.
Then the full physical family has rigidity.

No independence of the guards or descendants is assumed, and individual blocks may be infinite. A finite or summable guard bank is a special case. One may include an additional independently proved rigid block without a guard if treated as a fixed finite union.

## Proof

From an arbitrary sequence of cutoffs take a joint harmonic subsequential limit of location, the full physical count V, the guard count Z, and the count V_j of every block. Each count takes values in the compactified nonnegative integers, so the countable product is compact metrizable and this simultaneous refinement is possible. By the assumptions, Z=G(x) and V_j=W_j(x) a.s. for every j. The physical count satisfies V≥W by comparison to finite prefixes.

For m fixed, let W^(m)=Σ_(j≤m)W_j and G^(m)=Σ_(j≤m)1[A_j]. For every sufficiently large integer observation n, the implication
    V(n)>Σ_(j≤m)V_j(n) ⇒ Z(n)>G^(m)(n)
holds, since a physical hit outside the first m blocks forces an activated guard outside those blocks, and the first m guard activations have occurred. To pass to the joint limit, restrict to finite values of Σ V_j: on each such level the strict comparison of compactified integer counts is clopen, as is the right comparison with the finite locally constant G^(m). Thus the implication holds a.s. on finite W^(m). If W<∞ but V>W, it follows for every m that Z>G^(m). On this event G is finite by hypothesis and G^(m) eventually equals G. This contradicts Z=G. Therefore V=W a.s. The arbitrary original subsequence was refined, so all possible joint limits are unique.

This is a hierarchy: one can use a previous restricted arithmetic theorem at the guard level, independently of the core factorization chosen for physical descendants.

## Nonsummable dense guard example

Choose disjoint pools of primes P_shared, P_guard, P_private, each with divergent reciprocal-prime sum. Enumerate all nonempty basic cylinders on the P_shared-adic space, repeating each infinitely; for each choose a nonempty smaller host H_j with Σ_j μ(H_j)<1/4. For each host choose a finite bank of fresh P_guard primes t with Σ 1/t≥1/μ(H_j), and guards A_(j,t)=H_j∩{x=0 mod t}. Their periods are distinct by fresh prime indices. The guard reciprocal sum diverges, but the guards above any one host form a finite block; because the top hosts are summable, guard rigidity follows either from the composition theorem with the summable host bank, or directly from the uniform activated host-tail estimate. Almost every x meets just finitely many H_j, hence finitely many guards.

For every guard A choose an arbitrary finite nonempty collection of actual rows contained in it with periods multiples of its period, using unique P_private primes as needed to ensure distinctness. The guard rigidity theorem gives full physical rigidity despite divergent guard (and optionally divergent physical) raw reciprocal sum. The host union is dense in shared space and has Haar mass <1/4, so survivor mass is >3/4. This example is still compressible to the top summable hosts; it illustrates compositional reuse of a nonsummable guard lemma rather than establishing an intrinsic noncompressibility theorem.

A stronger width-hard example follows by choosing within each H_j a finite antichain of full shared-core cylinders A_(j,i)=H_j∩{x=0 mod q_i} with fresh shared primes q_i and Σ_i 1/q_i≥j/μ(H_j). Their local width integral within H_j is at least j. Attach to EVERY core a finite private-prime row bank of reciprocal mass at least one. Every nonempty clopen B in the full profinite space contains a product of a shared-core cylinder and an outside-coordinate cylinder; arbitrarily large j have H_j in the shared part. Thus ∫_Bω=∞. Deleting summably many physical rows removes at most finitely many entire core cylinders, hence cannot restore local integrability for this specified natural core factorization. Yet guard composition proves rigidity, and W finite almost everywhere. This supplies a distinct dense example of the strictness noted by Nemenyi, without requiring disjoint hosts.

## Three archive routes

- [July THM-2433 operation-fibre startup scar](https://github.com/eliottcassidy2000/math/blob/61df6ec63ca13772eac77f4d235a13ede447db57/01-canon/theorems/THM-2433-operation-fibre-deletion-incidence-and-startup-scar.md) distinguishes a legal retained dependency from its transitive shadow. A guard is likewise legal only at actual descendant activation.
- [October paid guard 27](https://github.com/eliottcassidy2000/math/blob/61df6ec63ca13772eac77f4d235a13ede447db57/05-knowledge/results/paid_guard_27_boundary_20261005.md) separates a local exit from root-level completed certification. Here each block must have full rigidity before the hierarchy closes.
- [Mersenne joint guards](https://github.com/eliottcassidy2000/math/blob/61df6ec63ca13772eac77f4d235a13ede447db57/04-computation/experiments/mersenne_joint_guards_20261014c.py) keeps the actual marked residue and activation sidecar. Guard containment without activation would not imply the key count comparison.

The remaining task is to find a rigid guard hierarchy for arbitrary arithmetic inputs or show how to handle the sector with infinitely many guards but finite physical multiplicity. The unrestricted problem is open.
