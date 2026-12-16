# The two-packet grid recovers all three five-packet compressions

Conditional on a 90-site equality word. Keep the notation of the [joint cross-packet identity](https://github.com/eliottcassidy2000/math/blob/d30883fce6a95cd924e81210dd31d4e77a91cbee/research/moore57-support90-cross-packet-and-grid-compression.md). The independently derived [row–column matching](https://github.com/eliottcassidy2000/math/blob/3225f33ebd63310e978c03e0958f18781d3b9fb2/research/moore57-support90-cross-packet-grid-matching.md) recovers the opposite-sign packet counts. Comparing **two rows** or **two columns** gives the missing same-sign counts, after subtracting an explicit polynomial in the support-cycle adjacency.

On the plus side let B be support-cycle adjacency, M the support–five-packet incidence, D the adjacency on the 90 plus five-packets, R the row incidence of the 45×45 two-packet grid, and H the adjacency within that grid. Then
```
R H Rᵀ = 38J − 34I − 35B − 2B² − B³ + M D Mᵀ.
```
For the minus side replace row by column and use the minus chart. Together with the cross read (R H C^T=32J+M L N^T), these determine the compression of the whole 180×180 five-packet adjacency to the two named 45-dimensional incidence row spaces. No inference is made about the complementary modes.

## Derivation

Set G=MMᵀ=11I+J−B−B², so G and B commute, and take P to be the adjacency block from plus five-packets to the grid. The support-to-five-packet block of A²+A=56I+J gives
```
M P Rᵀ = 10J − G − G B − M D Mᵀ.
```
Here a plus five-packet has no adjacency to the negative support, and a zero-packet has no support neighbors, so neither adds any terms. The factor ten comes from the number of five-packets through each plus support site.

Expand the plus-plus support block of A³=57A−56I+56J using (RR^T=45I):
```
57B − 56I + 56J =
 B³ + B(G+45I) + (G+45I)B
 + M D Mᵀ + R H Rᵀ + M P Rᵀ + (M P Rᵀ)ᵀ.
```
Substitution leaves the displayed same-sign formula. Each term counts named incidences or paths; no regularity of the induced packet adjacency D has been assumed.

## A pointwise new veto for same-sign banks

The H edges between two distinct rows form a matching, since otherwise two cells sharing a support site also share a common grid neighbor and create a four-cycle. The same is true of D edges between five-packet lists at two distinct support sites after removing a possible common packet. If the support sites are adjacent, both matching sizes are zero, by the four-cycle veto. If u and v are nonadjacent, the first matching has size
```
38 − 2(B²)_(u,v) − (B³)_(u,v) + (M D Mᵀ)_(u,v).
```
Thus the five-packet matching between those lists has at most 7+2(B²)_(u,v)+(B³)_(u,v) edges. In particular it has **at most seven** when the support sites lie in different cycles, or at cycle distance at least four. The bound is not implied by the ten slots per support site alone. As a consistency check, summing the three compressions recovers the corresponding three total five-packet edge counts, not just the aggregate adjacency spectrum.

This places named restrictions on the equality layout. It does not rule out a 90-site word or decide Moore-57.
