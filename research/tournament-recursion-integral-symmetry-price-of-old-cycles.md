# A tournament can preserve the old cycle and still charge for a symmetric representative

The [binary tournament refinement theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/99332aac152efe8598d8b5820b34c49b8d2fea2b/abstract-concepts/tournament-refinement-equivariant-reverse-and-transitive-face-recursion.md) says genuine automorphisms never cause the even-midpoint failure in characteristic two. Over the integers there is a new issue at *odd* primes: an invariant homology class need not have an invariant representative projecting to that class with coefficient one. Here is its exact index for independent fiber symmetry.

Let a tournament be substituted at each named parent vertex v by a fiber with m_v vertices and a transitive permutation group H_v of genuine automorphisms. Use K(T), the simplicial complex of transitive faces, with the orientation given by the total tournament order on a face. Let H=∏_v H_v act independently inside the fibers. The parent projection is p. On each transverse lift of a marked coarse k-face σ, write W_σ=∏_(v∈σ) m_v. Then on **invariant chain cycles over Z**,

    p(Z_k(fine;Z)^H) = Z_k(coarse;Z) ∩ ⊕_σ W_σ Z[σ].

In particular the exact local lattice index can depend on the whole orbit product, not simply the fine/coarse homology ranks or the existence of a field-valued section.

**Proof.** Invariant coefficients are constant on each transverse orbit, and independence and transitivity make that orbit have size W_σ. Internal faces whose support collapses project to zero, so divisibility by W_σ is necessary for every coefficient. For sufficiency let Θ_σ be the sum of all transverse lifts of σ. The coefficient on Θ_τ in ∂Θ_σ, for τ=σ\{v}, is the ordinary oriented sign times m_v=W_σ/W_τ. For a coarse cycle z with z_σ divisible by W_σ, set its fine representative to Σ(z_σ/W_σ)Θ_σ. This is invariant, has the prescribed projection, and each coefficient of its boundary is (∂z)_τ/W_τ=0. No higher fiber faces are required for this witness.

## Independent turns versus the same turn in all three charts

Take the old tournament C₃, replacing each vertex by the r-fold directed-triangle tower U_r with m=3^r vertices. The transitive-face homology of the refined complex still has precisely one integral H₁ generator: the tensor decomposition in the binary note also works over Z after selecting arbitrary marked points, since all the recursive homologies are free and the empty-S summand is the original circle. The group actions are trivial on this H₁ because p is an isomorphism there.

- **Independently rotated fibers.** The old fundamental cycle lifts as an invariant integer edge cycle only after multiplying by m². All m² cross edges per side give a balanced witness, and each cross-edge orbit has size m². The integral price is exactly 3^(2r).
- **Synchronized rotations.** Identify the three identical fibers and apply the *same* transitive permutation to all of them. Any cross-edge orbit projects onto every source vertex with equal multiplicity, so the old coefficient is divisible by m. The orbit of the matching j→j across each old edge gives a cycle with coefficient m. The exact price falls to 3^r.

These are two genuine actions on exactly the same tournament and the same old/fine homology. Correlating the symmetry changes the integral price by a factor 3^r. In binary arithmetic both factors are units and disappear. Over Z/3^N the independently symmetric old edge coefficients can be exactly the multiples of 3^(2r), and the synchronized coefficients exactly the multiples of 3^r: the same orbit divisibility gives the lower bound, and the exhibited balanced cycle gives every multiple, including zero. Thus a fixed 3-adic precision eventually loses the old invariant **edge** representative even though the ordinary H₁ class persists at every stage.

This does not manufacture an arithmetic shtuka. It gives a precise possible test of prime-weighted loss on a named chart: retaining the right cohomology group is not enough to transport an invariant chain with controlled integral coefficients.

## Cross-index

- [October converse cycle indices](https://github.com/eliottcassidy2000/math/blob/180c75be1a3e50d0f86e4095c1e454b726d83883/05-knowledge/results/session80_tournament_symmetry_20261027/CONVERSE_RECOVERY.md) kept the action separate from unlabeled totals; here independent versus diagonal action changes the orbit product.
- [The full-icosahedral cycle-register reverse](https://github.com/eliottcassidy2000/math/blob/fbc2a25b2b21715f02ddfa2ff7f6294ebc596db5/research/golden-geodesic-full-equivariance-on-cycle-registers.md) reads an odd face orbit in characteristic two. The present obstruction is the *valuation* when an odd orbit need not be a unit.
- [Classical marked-join loss](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a30b5513180c78a73ea29f19392b3fe6c8e94b81/research/marked-join-loss-transport-entropy-classical-flag.md) relates local index loss to the integral comparison rather than rank; the present index explicitly prices symmetry of representatives.
- [Spherical 3+1 balanced energy](https://github.com/eliottcassidy2000/math/blob/44f8697a22781c913dbb498bb60e61b85cdc88d4/research/geodesic-three-plus-one-fractal-balanced-charge-energy.md) is the complementary case where a central orbit of size one can pay a congruence that size-three orbits cannot.
