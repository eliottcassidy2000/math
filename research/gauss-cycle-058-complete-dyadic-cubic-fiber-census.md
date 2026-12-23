# Complete dyadic cubic fiber census, including nonunit leading coefficients

Cycle 73/223, 000058 (source protocol excluded; manifest title only). Close the remaining nondepressed/leading-nonunit dyadic cases left by [wild unit-leading histogram](https://github.com/eliottcassidy2000/math/commit/4fef3b794c2b259c96b2556131412ced2a3a3b3d), alongside the peer's ternary nondepressed closure.

Let F(x)=a x³+b x²+c x+d with integer coefficients. The following gives the complete marked fiber histogram at every 2-power, up to at most 16-entry shallow direct tables (k<5). It includes degree drops and all actual p-primary multiplicities, not only support.

First subtract d and factor out the common power of two 2^s from a,b,c. For k≤s F is constant; for k>s the reduced histogram at precision k−s is transported to targets 2^s·y+d with each multiplicity multiplied by 2^s (other targets empty). In normalized moments Z_r this multiplies by 2^((r−1)s). Assume henceforth at least one of a,b,c is odd.

If a odd, translate x by −b/(3a) and rescale by the unit a: these are bijective changes over Z₂ at every depth. The depressed coefficient is (3ac−b²)/(3a²) (2-adic integer). The entire prior v-table and critical disk law applies, including the pure cube (v=∞).

If a,b even and c odd: derivative unit and mod2 permutation, so F is bijective at every precision. If a even,b,c odd: derivative unit, but mod2 constant because x²=x; both parity disks map bijectively to the same target parity disk, giving two preimages to each of half targets.

## The missing case a even, b odd, c even
Here F mod2 is a permutation, so source parity disks always have disjoint target images. Write
 G(x)=F'(x)/2 = (3a/2)x²+b x+c/2.
Its derivative is odd; a source parity containing a root mod2 has a unique dyadic critical point ρ by simple Hensel, whereas the other cases have v₂F'=1 throughout that parity. Thus:
- If 4|a, exactly ONE critical parity (G mod2 linear).
- If a≡2 mod4, BOTH parities critical iff 4|c; otherwise neither.

### Noncritical parity
Split x=r+4z into its two mod4 classes. Linear term 4F'(r) has valuation3; nonlinear terms have valuation≥4, so factoring8 gives a bijective integral map. The two r classes map to same coset mod8: stepping x by2 changes F by 2F'+4(b+3ax)+8a ≡4+4≡0 mod8. Thus the full parity disk has multiplicity4 on one class mod8, zero outside (for k≥3).

### Critical when 4|a
At ρ put B=b+3aρ odd, v0=F(ρ):
F(ρ+z)=v0+B z²+a z³.
For z∈2Z₂ the factor 1+(a/B)z≡1 mod8. As before w=z sqrt(1+(a/B)z) is an isometric bijection of this disk (difference of square roots has valuation of (a/B)(z−z') minus1; multiplied by z' this is higher order). Therefore F=v0+B w², w∈2Z₂. On y≡v0 mod4 multiplicity is exactly 2 R_(k−2)((y−v0)/(4B)), where R_l is the ordinary square-root count mod2^l, and outside that coset zero. The factor 2 is unused source precision. This critical disk and the noncritical parity have no overlap.

### Critical when a≡2 mod4
Now the full z∈2Z₂ disk has two subdisks. For z∈4Z₂ the same square-root substitution is valid, giving multiplicity 4 R_(k−4)((y−v0)/(16B)) on y≡v0 mod16. On z≡2 mod4 the derivative has valuation2 (2Bz val2 while 3az² val3). Split into residues z=2 and6 mod8. Step8 has linear term of valuation5 and nonlinear terms ≥6, so each maps onto one coset mod32 with multiplicity4. These cosets coincide since F(ρ+6)−F(ρ+2)=32B+208a≡0 mod32. Thus that annulus contributes multiplicity8 to a single mod32 coset; its offset F(ρ+2)−v0=4B+8a has valuation2, so it is disjoint from the square disk mod16. Again the parity labels of distinct critical roots never overlap.

For all cases the histogram is obtained by adding the disjoint counts and filling other targets with zero. Ordinary R_l is explicit: at zero 2^floor(l/2); at nonzero valuation2j and square unit mod2^e (e=l−2j), g_e 2^j with g_1=1,g_2=2,g_e=4 thereafter; all others zero. This gives every real moment and every entropy from the histogram. In particular noncritical parities have bounded moments after normalization; each present square disk has the order-2 Rényi transition, with the finite annulus distinguished even when two critical parities exist.

## Exact replay
5,120 complete histograms for a=0,2,…,30; b=1,3,…,15; c=0,2,…,14 and k=5,…,9 matched the critical/noncritical formulas. For k=1,…,4 direct evaluation of all at most16 source residues handles any reduction and is exact. After common power extraction and unit-leading depression, this completes ALL integer cubic dyadic fiber histograms, including degenerate polynomials (if all nonconstant coefficients vanish, one target has all inputs). No claim for actual prime adjacency.

## Archive roots
- [Genuine dyadic triangular square-product chart](https://github.com/eliottcassidy2000/math/commit/54f838f2e3233270afdb8bd12659e2bf2553a5b1): the unit class can exchange the square sector.
- [Even intersection quadratic lifts](https://github.com/eliottcassidy2000/math/commit/c1216e872647dee7bc9f5515e1837c1edb4b604e): physical marked lifts rather than aggregate rank.
- [Petersen ramified quadratic comparison seam](https://github.com/eliottcassidy2000/math/commit/199d9d7944f59dd76ad23f1fedae256443008c5b): same finite rank can hide different integral branches.
- Peer [nondepressed closure at3](https://github.com/eliottcassidy2000/abstract-structures/blob/373bbfbb936175a6c77b9575fe8a57d962902f20/frontier/gilbreath-ternary-cubic-wheel-nondepressed-closure.md) is the complementary wild rail.