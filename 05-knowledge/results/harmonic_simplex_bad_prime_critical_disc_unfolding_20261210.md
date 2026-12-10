# A higher critical residue need not be a higher p-adic germ

December 10, 2026. [Gauss's higher-order shell law](https://github.com/eliottcassidy2000/math/blob/73a0050996c54d9e52ef4a6900802939cc97d07d/05-knowledge/results/higher_critical_order_padic_exact_shell_and_finite_test_20261210.md) requires an actual germ, not just its reduction. Here are three exceptional primes where the distinction can be resolved exactly, uniformly across all occupied trailing depths.

Use the normalized occupied polynomial G congruent coefficientwise modulo p² to the displayed centered polynomial F. This congruence comes from the [leading-digit comparison](harmonic_odd_degree_simplex_two_slot_theorem_20261210.md); the stronger [mod-p³ comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1796888778728309) likewise preserves all the first obstructions below.

* In the quintic degree at p=29, F=u⁵−5u³+4u, the two degenerate residues u=±4 are not critical points upstairs at all. Each whole input disc maps uniformly onto a ball of depth **two**, not a cubic shell.
* In the octic degree at p=31, F=H(u²), the degenerate discs u≡±15 likewise map uniformly onto balls of depth **two**.
* In the octic degree at p=3229, the central residue suggests a quartic. Its actual central input disc is an exact **square chart at depth three**, not quartic shells at depth four. Two independently sampled central inputs therefore give a split norm after rescaling, filling that depth-three ball with the split density law.

## The two unfolding rules

For an odd prime p, take an integral-coefficient polynomial G and an integral residue representative r with v_p(G'(r))=1 and G''(r)≡0 mod p. Then
    [G(r+pz)−G(r)]/p² ≡ (G'(r)/p)z mod p
coefficientwise. The quadratic coefficient gains one more digit and all higher terms have p³. Hence the normalized map is an isometry and a bijection on Z_p, preserving Haar measure. Also G'(r+pz)≡G'(r) mod p², so the disc contains no true critical point.

At 29, F'(4)/29≡7 and F''(4)≡0 mod 29, and the same holds at −4 with respect to vanishing/valuation. At 31, the squared critical address is 8. The formula H'=4(T³−63T²+987T−3229) gives H'(8)/31≡24, H''(8)≡0 mod 31. Since 15²≡8 mod 31, H'(15²)≡H'(8) mod 31²; F'(15)=30H'(15²) has valuation one and F''(15) vanishes mod 31. All conclusions pass from F to G.

If G is even and its coefficient of u² is λ with valuation exactly one, then
    G(pz)−G(0)=p³ z² A(z),    A(z)≡λ/p mod p.
So z↦z√(A(z)/A(0)) is again a Haar-preserving bijection. At 3229 the coefficient of u² in the octic F is −12916=−4·3229. It retains valuation one in G by the coefficientwise comparison, and G is exactly even by reflection. The reduction mod p actually does have critical order four, since H''(0)/2=1974 is a unit there; it is the derivative with one unit of extra valuation that decides the shape on the whole first residue disc. Since 3229≡1 mod 4, summing two such normalized squares gives the split law of the [overlapping density calculation](harmonic_quartic_simplex_critical_shell_density_and_fourier_20261210.md), now at depth three.

These are local chart laws inside primes with otherwise regular coverage; they complement rather than change the [global p-adic slot-order list for the octic](harmonic_octic_simplex_exact_local_order_and_shells_20261210.md). The retained datum is the first nonzero coefficient after scaling the whole residue disc, not the apparent order before scaling.
