# Exact residue fingerprints of two-bank Smith repairs

The [two-bank site threshold](https://github.com/eliottcassidy2000/math/blob/3ff45867cbf9ee1290ef223e8bd1cb40609482df/research/riemann-erdos935-exact-two-pair-bank-site-threshold.md) gives the minimum even and odd widths for odd Smith denominator. Here the residue distribution of each bank is classified, not just the minimum width. In particular for **even D at its minimum width D**, neither bank can use both residue parities: one bank uses every even residue exactly twice; the other uses every odd residue exactly twice.

Use the standard all-but-one comparison matrix M=J−I of size D+1. The cleared per-site demands h are integers, the baseline x*=M⁻¹h is strictly positive, the degree prices are strictly positive, and gcd(D,Σh)=1. Let c=−Σh mod D. A bank is one retained pair graph used for one or more degrees. Given a price-preserving integral allocation with at most two graphs, let S(v) and T(v) sum the integer deviations in each graph's group of degrees at site v. Invertibility gives S(v)+T(v)≡c mod D at each site.

**Classification.**
- For odd D, the residue multiset of S is uniform on all residues modulo D, with multiplicity m=k/D. For even k it has even m; for odd k it has odd m≥3. Every m≥2 is attainable with enough baseline room.
- For even D, k must be even. The residue multiset of S has constant multiplicity m₀ on the even residues and m₁ on the odd residues; **both are even**. Conversely any such multiplicities with k=(D/2)(m₀+m₁)≥4 are attainable with enough baseline room. The multiset of T swaps the two multiplicities.

The realizability here is of comparison allocations, not nearby positive integers. Room min x*≥D is more than sufficient, and is available on the [narrow natural-grid prime banks](https://github.com/eliottcassidy2000/math/blob/7bbc9f90fd3b6d6712ef504c0a103e166f1d136e/research/hardy-erdos-smith-pair-repair-minimum-sites.md#odd-kd5).

## Necessity

Each bank must be fractionally perfectly matchable: a deficiency gives a negative-cost deviation in one degree, which can be made small using the interior baseline. With positive degree prices, every pair in an extreme fractional perfect matching is tight for every degree using its bank. Such an extreme support is a union of disjoint edges and odd cycles. For completeness, a vertex of support-degree one forces its sole incident weight to one and forms an isolated edge. The remaining support has minimum degree two; any component with more edges than vertices has a nonzero incidence null vector, contradicting extremality. It is therefore a cycle, and an even cycle also has an alternating null vector. On an edge the bank sums are opposite, and on an odd cycle they are zero.

So the multiset of S, as well as that of T, is invariant under negation. Because T≡c−S, the multiset of S is also invariant under s↦2c−s, hence under translation by 2c. For odd D this gives uniformity. If k is odd, each extreme support needs an odd cycle, so the multiplicity of zero is at least three; parity follows from k=mD.

For even D, total integral mass already forces D|k. The translation has two orbits, the residue parities, giving constant m₀,m₁. Since k is even, the total number of vertices on the odd cycles of an extreme support is even. All those vertices give zero in the bank's residue multiset. Every remaining zero-residue vertex comes in a pair (its mate is its negative). Thus the multiplicity of zero for each bank is even. As c is odd, the zero multiplicities of S and T are respectively m₀ and m₁.

## Attainment

Assign the desired residue multiset to the sites in S and set the residue of T to c−S. The two multisets are both invariant under negation. For each bank separately, pair all nonzero residues with their negatives, using integer lifts of absolute value at most D/2 and opposite within each pair. A self-opposite nonzero residue occurs evenly often and takes alternating lifts ±D/2. At even width pair the zero slots; at odd width reserve three for a triangle and pair the others, with zero adjustment throughout. These edges and optional triangles are the two retained banks. Put each bank's integer adjustment into just one degree using that graph, and use zero adjustment for the other degrees.

Every retained pair is tight, and the sums of deviations vanish in each degree, so the price is unchanged. At each site the sum of the new loads is divisible by D, so M⁻¹ gives integral masses. The displacement in any coordinate is at most 1+D/2 from the two shifts, which makes the claimed margin sufficient. The construction uses the minimum number of retained comparisons per degree. The obstruction in the even case is more precise than the statement that the minimum width is D: it identifies the only residue distributions possible there, independent of how dense either graph is.
