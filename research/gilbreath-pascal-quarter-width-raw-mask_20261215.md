# Quarter-period widths let one suffix flip be cheaper to mask jointly

For a T=2^k binary packet, the [full-width single-flip theorem](https://github.com/eliottcassidy2000/math/blob/ae808ea03e36f8e5982c02d1edd022d157fd24f5/research/gilbreath-arbitrary-boundary-traces-and-exact-carry-masking.md) says that mixing raw boundary edits never improves on the cheaper pure boundary. That conclusion needs the width hypothesis: it fails for **one flip** at a quarter-period width residue. This differs from the [full-width two-flip saving](https://github.com/eliottcassidy2000/math/blob/9a9c2514ef2638f0a55856b285d39e7392d87666/research/gilbreath-pascal-joint-mask-fixed-address-factor.md) and the [half-width channel split](https://github.com/eliottcassidy2000/math/blob/776697591c2a59d7b862bf37b067f782824ffcbe/research/gilbreath-pascal-face-mask-half-period-width_20261215.md).

## Factor the width twist before counting edits

Use the exact parity equation modulo v^T:
```
P(v)=C(v)+(1+v)^(-L) J(Y)(v).
```
Here C and Y are raw incoming and terminal edit words and a flipped suffix bit at j contributes (1+v)^(−j−1). In dyadic degree coordinates J uses tensor columns (e₀+e₁,e₁). Suppose L is divisible by 2^s and write r=L/2^s modulo 2^(k−s). The twist is (1+v^(2^s))^(−r). Writing each exponent as i+2^s j, 0≤i<2^s, proves the factorization
```
terminal dictionary = J on the s low bits ⊗ [(1+w)^(-r) J on the high bits].
```
This is in raw coordinates: multiplications in w=v^(2^s) cannot carry into the lower index i.

If the flipped complemented residues form a cube face, strip the low digits as follows. A fixed-one low digit doubles the incoming budget; a fixed-zero low digit doubles the terminal budget. A free low digit has target e₁, a unit in both dictionaries, so costs nothing additional. More explicitly, if there are m fixed ones and n fixed zeros on the low bits, feasibility with budgets (c,y) is exactly feasibility for the high face at (floor(c/2^m),floor(y/2^n)). The proof works without making the high dictionary Pascal: use monomial coordinates on low fixed ones and J on low fixed zeros. The contracted target is a grid of identical high targets. Choose the cheapest incoming row and cheapest terminal column and restrict to their cell; each physical edit contributes at most one high edit there. Contract each free low digit by e₀↦0, e₁↦1; this acts by at most one bit on either input dictionary. Conversely, tensor any high mask with the low target, where its two basis weights are exactly 2^m and 2^n. This is the fixed-address reduction of the cited full-width result applied only on the bits the twist does not touch.

## The four-coordinate table

For widths L≡T/4 or 3T/4 modulo T (k≥2), only the highest two bits remain. Encode four-coordinate binary vectors by the integer having those coefficients as bits, zero-based. The high terminal columns are (5,6,4,8) for L≡T/4 and (1,14,4,8) for L≡3T/4. The marked pair below is written high bit first; a star means free. The table lists minimal ordered budget pairs (incoming, terminal) on these four coordinates.

| High face | quarter | three quarters |
|---|---|---|
| 00 | (0,2), (1,0) | (0,1), (1,0) |
| 01 | (0,2), (2,0) | (0,4), (1,1), (2,0) |
| 10 | (0,1), (2,0) | (0,2), (1,1), (2,0) |
| 11 | (0,4), (1,2), (2,1), (4,0) | (0,2), (1,1), (4,0) |
| 0* | (0,2), (1,0) | (0,3), (1,0) |
| 1* | (0,3), (1,1), (2,0) | (0,2), (1,1), (2,0) |
| *0 | (0,1), (1,0) | (0,1), (1,0) |
| *1 | (0,2), (1,1), (2,0) | (0,2), (1,1), (2,0) |
| ** | (0,1), (1,0) | (0,1), (1,0) |

The table follows directly by XORing the selected terminal columns against the face target and taking the nondominated pairs of weights over all 16 terminal vectors. For example, one flip with high bits 11 and two ones and two zeros in its four low bits at T=64, L≡16 mod 64 has pure costs 16 at either end. But the achieved minimal mixed pairs are (4,8) and (8,4), costing **12** in total. In the three-quarter width the same address has minimum 8, attainable on the terminal side or split (4,4).

Exhaustively compared the scaled table with every terminal vector for every face and both width residues at T=4,8,16: all 3,330 face/width/incoming-budget entries matched. This only concerns masking in the raw parity observer. It does not manufacture integer boundary values, let alone consecutive-prime windows.
