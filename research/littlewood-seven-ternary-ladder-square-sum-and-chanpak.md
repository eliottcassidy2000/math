# The 7,21,63 ladder: signed Collatz, square sums, and two Chan–Pak reads

Put S_k=7·3^k, a_k=(S_k−1)/2, b_k=(S_k+1)/2. The pairs are (3,4),(10,11),(31,32),… . The recurrence a_(k+1)=3a_k+1, b_(k+1)=3b_k−1 uses the two affine **numerators** of the signed Collatz maps. It is not a joint shortcut orbit: the odd member alternates, and actual shortcut steps require their division and parity guard. Compare the [archived paired dyadic clock](collatz-reciprocity-ray-exact-dyadic-clock.md).

## Square-sum: induced edges versus bridges through other integers

Every a_k is isolated in the graph induced by all the ladder endpoints. Lower/lower sums are 6 mod 7, a nonsquare. The same-rung sum a_k+b_k has 7-adic valuation one. For a mixed pair at different rungs, removing the 3-power 3^min(k,l) leaves 7(1+3^|k−l|)/2≡2 (mod 3). If the removed exponent is odd, the valuation at 3 is already odd; otherwise the residual nonsquare prevents a square. These proofs do not constrain connections via vertices off the ladder.

Among upper endpoints only **even-indexed** b's can be incident to an induced edge: for k≡0,1,2,3 mod 4 the residues of b_k mod 8 are 4,3,0,7. Neither 3 nor 7 can be added to any member of that set to give a square mod 8. In addition, two indices k≡l≡0 (mod 4) never give an edge, by b_k+b_l≡3 mod 5. The first surviving edge is b₀+b₂=4+32=36. An exact integer-square census across all ladder endpoints with indices 0 through 300 found only that edge. This is not a classification of all upper/upper edges; no fixed finite modular wheel can distinguish an isolated solution from all large exponent aliases. In particular the separate three-edge paths that use intermediate integers do not contradict the induced isolation result.

## Zsigmondy: apply it to separation, not to the rung totals

The totals S_k themselves never gain a prime beyond 7 and 3. At separation d≥1 the same-side difference is 7·3^k(3^d−1)/2. After stripping the fixed primes {2,3,7}, a prime with multiplicative order exactly d first marks that separation for **every d≥3 except d=6**, by [Zsigmondy](https://zenodo.org/records/2131326). The cases d=1 and d=2 have only 2 before stripping. At d=6, the factorization 3^6−1=2³·7·13 has its order-six prime 7 already in the fixed shell; 13 has order three. This is an exception after stripping, not an exception to Zsigmondy's theorem for 3^6−1. The opposite-side *sum* has the normalized factor (3^d+1)/2; for all d≥2 except d=3 it has a new prime outside the fixed shell of order 2d, by the same theorem at 2d. The exceptions are (3+1)/2=2 and (3³+1)/2=14.

On the dyadic side, the only Mersenne values anywhere on the total ladder are 7=2³−1 and 63=2⁶−1. Otherwise a primitive divisor of 2^m−1 would be either 3 or 7, of orders 2 and 3. The lone relevant exceptional exponent of the theorem is m=6. Hence 21 is not a missing power-of-two clock, and 63 is exactly the exceptional reuse of the two old primes.

## Binary/ternary Chan–Pak: the lower member of the next rung is a packing test

Use [Chan–Pak's Hamilton path problem](https://arxiv.org/abs/2308.10214), [Grinberg–Stanley's odd-cycle formula](https://arxiv.org/abs/2307.05569), the [strong order-six exclusion of 21](../05-knowledge/results/chanpak_21_latin_row_transport_20261209/README.md) and the [ternary count atlas](../01-canon/theorems/THM-4950-ternary-chan-pak-lane-reduction-and-order-ten-census.md). Write I_T(t)=Σ_j α_j t^j for packings of j mutually disjoint directed odd cycles, with α₀=1. Then H₂=I_T(2) is the number of Hamilton paths; H₃=I_T(3) is the different ternary count. The exact identity
```
H₃ − (3H₂−1)/2 = Σ_(j≥2) (3^j−3·2^(j−1)) α_j
```
has strictly positive coefficients on the right. Its equality is precisely the absence of any two disjoint odd cycles. On the total ladder (3H₂−1)/2=a_(k+1): the companion lower endpoint of the next rung is exactly the **zero-packing-defect** ternary coordinate.

This explains why the listed binary holes 7,21 and ternary holes 10,31 lie on parallel coordinates, but the affine identity does not alone prove any hole. At the next rung both reads can be realized by **the same strong tournament**, not just unrelated witnesses: the eight outgoing masks (least significant bit labels vertex 0) are
```
[2,108,217,1,75,221,9,91].
```
There are 8 directed triangles, 17 directed pentagons and 6 directed heptagons, and zero mutually disjoint odd-cycle pairs; strong connectivity follows by reachability from each vertex. Thus I_T(t)=1+31t and (H₂,H₃)=(63,94). The upper member 95 is not a ternary value because ternary counts are 1 mod 3. This is a real companion shift from (7,10) and (21,31) to (63,94), not a claim about the two members of the same pair becoming two path counts.

Ordinally appending r directed triangles multiplies the polynomial by (1+t)^r. This realizes every later binary total 63·3^r while the ternary value becomes 94·4^r, **not** the corresponding lower endpoint once r>0. The square-sum edge recurrence and the tournament multiplication agree only after using the correct marks; multiplying only the binary scalar loses the odd-cycle packing defect. The global Chan–Pak and Collatz conjectures are not resolved here.

**Replay.** For the square census iterate the exact power coordinate and test with integer square roots (mixed and lower/lower pairs were excluded in the theorem). For I_T enumerate increasing least labels of directed cycles, allowing the subsequent vertices in all directed orders; record the support mask and test support disjointness. Separately the subset endpoint recurrence for Hamilton paths gives 63 on the displayed mask.
