# The 45-switch layout: three-row torsion and signed rail stops

These are two exact gluing tests responding to the [width-45 full-conductor read](https://github.com/eliottcassidy2000/math/blob/baf4ecd62a3881f5a257adbb1102392cc42d9be2/research/gilbreath-full-conductor-curried-rank.md), the [Petersen–level-11–Ogg archive](https://github.com/eliottcassidy2000/math/blob/649f633f9283fd49540fd0e4f53c3d393ae5497d/05-knowledge/results/petersen_torsion_ogg_prime_roles_20261208/README.md), and the [signed table rail](https://github.com/eliottcassidy2000/math/blob/4eddda5375d4a48eedb312faa3fa6fa26fc236c4/research/heraclitus_fermat_offset_bott_wedge_two_sided_collatz_rail_20261215.md). The first 45 is a coordinate dimension and the second 45 is a set of named switches. The following count explains a natural 5×9 layout of the latter, not a canonical transport of the CRT tensor into that layout.

## Three retained rows have the triangle critical group

In the [nine-clock exchange graph](https://github.com/eliottcassidy2000/math/blob/0d8544b5afd1590091fe17849e9db764a984969a/research/paley-nine-duad-exchange-six-petersens-and-final-spheres.md), each switch joins disjoint duads of six marks. It crosses the four Petersen seams in their union. The two unused marks give its missing duad. Each of the 15 missing duads occurs three times, from the three pairings of the other four marks.

Use the archived one-factorization of K₆ on those marks. Its five perfect matchings can be indexed by the five bypass packets of Petersen edges, each packet the three nonidentity elements of one Klein four in the level-5 projective model. Group switches by the color of the missing duad. Each row consists of three missing duads, each repeated three times, giving **five rows of nine**. Uniform weights within a row give 6 switches crossing each seam, so centered seam data cannot be recovered from row sums. A deterministic partition of the switches that retains all six seam indicators exactly must separate all 15 missing duads, and 15 bins suffice.

The integral question is different. Keep the number of switches in each retained row fixed, and permit signed unit transfers within that row. Let L be the image of those transfers among the six seam counts. It lies in A₅={x∈Z⁶ : Σx_i=0}. The three switches of one missing-duad type have the same image, and a transfer between types produces the difference of the two duad indicators (up to sign).

**Result.** For any three retained rows, A₅/L ≅ Z/3. For any four, L=A₅. Thus three rows have full rational rank five but miss an integral mod-three mark, and one more row repairs it. This result holds for every one-factorization of K₆.

To see it, delete the other two rows. Two disjoint perfect matchings of K₆ form a 6-cycle, so their complement is a triangular prism. Label the two triangles x₁,x₂,x₃ and y₁,y₂,y₃, with vertical edges x_i y_i. No retained color can be all three vertical edges, because the two remaining triangles could not be split into perfect matchings. Each retained row therefore has exactly one vertical pair and the complementary edges in the two triangles. In Z⁶/L, let X=Σx_i and Y=Σy_i. Row i identifies
```
x_i+y_i = X−x_i = Y−y_i.
```
The first identities give y_i=X−2x_i and Y=X. The second ones now give 3x_i=X, and hence y_i=x_i. Conversely these reduced relations imply all original ones. The resulting quotient is Z³/(3I−J)Z³ ≅ Z ⊕ Z/3, the triangle Laplacian presentation. Total seam change detects the free coordinate, leaving Z/3 on A₅. Explicitly a torsion detector can give weights 0,1,2 to the three vertical pairs; its dot product modulo 3 is well defined on changes in A₅. A fourth row is an alternating perfect matching of the omitted cycle, so its three image classes are x_i+x_j with i≠j. Their differences kill the generator; one such row transfer, with chosen sign, repairs any residual class. For all unbudgeted switches (no fixed row totals), the integral image consists precisely of the vectors of total divisible by four: comparing duads with a common endpoint generates A₅, and each switch column has total four.

Thus at 21 the three-row map on total-zero changes has image of size 3⁴7⁵: reduction at 7 is full, while reduction at 3 lacks exactly the displayed detector. Knowing the target modulo 7 cannot repair the lost mod-3 coordinate. This is an actual graph-lattice analogue of a common-read obstruction, but its detector is additive and **not** the signed square-root equation at 21. The factorization comes from the archive's level-5 torsion action. The prime 3 is in [Ogg's set](https://arxiv.org/abs/1411.5354), but the triangle presentation is why it occurs here. The fifteen duads still do not acquire equivariant Ogg-prime labels, and this calculation does not determine any Smith invariants of the rank-45 CRT flattening.

## What survives along a signed 3/4 rail

In the preceding lattice toy model, require every point of a homothetic rail x↦3x/4 to stay in the three-row lattice L. A marked x allows j forward and k backward steps exactly when x∈4^j3^k L, by writing x in any integral basis of L. The ambient A₅ divisibility test plus an initial mod-3 check is weaker: if z∈A₅ has nonzero detector, then x=3z has zero detector and is divisible by 3 in A₅, but its backward step 4z fails. Forward multiplication by 3/4 on an integral ambient input, whenever defined, kills the detector; reversing it must keep a divided address. The [archived matrix-growth 9/4 argument](https://github.com/eliottcassidy2000/math/blob/649f633f9283fd49540fd0e4f53c3d393ae5497d/01-canon/theorems/THM-4568-the-nine-fourths-growth-lemma-is-exactly-sharp.md) is a different use of 3/4 and supplies no torsion or square-sieve transfer by numerical equality.

For the actual signed offset *neighbor test*, something parallel can be computed exactly, without replacing the full square equation. On L₀ consecutive marked states h_i=(3/4)^i h₀ and an odd prime ell≠3, put lambda=3/4 mod ell and d=ord_ell(lambda). A prime of h_i−1 requires +2 to be a square, and a prime of h_i+1 requires −2. Therefore the forbidden starting residues are exactly the union of backwards lambda-orbits of length L₀ from the illegal neighbor values +1 and/or −1. Its size is

| ell mod 8 | Number of starting residues excluded by this neighbor test |
|---|---:|
| 1 | 0 |
| 3 or 7 | min(L₀,d) |
| 5, d odd | 2 min(L₀,d) |
| 5, d even | min(2L₀,d) |

For the even-order row, the two forbidden arcs of exponents are opposite in the cyclic group of order d. The odd-order cosets are disjoint. This gives an exact finite CRT density for this necessary sieve on any collection of primes ell≠3 (the powers of 4 and 3 imposing integrality are units there). At ell=3 every state after the first is zero mod 3; the first state alone excludes +1. The usual squared-offset sieve may exclude many additional residues.

Two consequences keep the sign physically marked:

1. At ell=7 the multiplier is −1, so any packet of at least two states excludes both +1 and −1 at **every** address. Entering the legal plus neighbor 1 would force the illegal minus neighbor −1 at the next or previous address. More generally an ell≡7 mod 8 prime factor of h_i−1 with even order d cannot occur when the packet includes the address i+d/2 or i−d/2. The same statement with signs reversed holds for ell≡3 mod 8 other than 3. This cannot be read from the one-state presence of a root alone.
2. For even h satisfying both neighbor gates, h≡0 or 2 mod 8: h−1 can only be 1 or 7 mod 8 and h+1 only 1 or 3 mod 8. If every state of a j-forward-step packet passes and j≥1, the penultimate state is divisible by four and therefore by eight. This strengthens the forward divisibility condition on h₀ to 2^(2j+1)∣h₀. It concerns a packet of actual candidate offsets, not closure of the full conic under the rail.

The old mixed example at 21 remains valid: local signs for the constant ±2 wall disagree, while the correct twisted wall can pass (at h=8 it is 2h=16). That single-address rescue is not a guarantee that the neighboring rail addresses pass. The results concern the exact 45-switch aggregate and necessary Fermat-offset charts. They prove no second orientation, no sixth Fermat prime, and no bound on actual consecutive-prime Gilbreath slabs.
