# Linear binary-tail reserve and exact dyadic horizons

This extends Euler's [bounded-tail automaton](https://github.com/eliottcassidy2000/math/blob/a0be536e2371171441afa0c5ccca3aad8bb805f0/research/euler-gilbreath-exact-bounded-tail-reserve-automaton.md) via the shared tensor, staircase boundary, and Rule 90 address. Write (D_b(v)_i=|v_i-v_{i-1}|) with (v_0=b) at each sweep; (v) has (k) coordinates in ([0,G]). Let (R(G,k)) be the sharp number of old binary 1s guaranteeing all (k) terminal leading differences are at most 1, for every incoming vector. Zeros may be interspersed arbitrarily.

**Theorem.** For integers (G\ge2,k\ge1), put (h=2^{\lfloor\log_2 k\rfloor}). Then
[
 (G-2)h+1\le R(G,k)\le (G-2)k+1.
]
Equality holds at every dyadic horizon, for every cap. Moreover (R(3,k)=k+1) at every horizon and (R(2,k)=1). This replaces the earlier superlinear Pascal bound by a linear bound simultaneously in the cap and horizon.

## 1. A cap-transfer theorem using the same marked binary prefix

For any finite row in ([0,G]), if its iterated absolute difference at the apex is (G>0), then all original entries lie in ({0,G}). Indeed, going backward from the apex, a row consisting only of 0 and (G), with at least one (G), forces the preceding row to have the same property: the (G)-edge has endpoints 0 and (G), and each adjacent edge either keeps the value or switches endpoints. Repeat.

Given a scan word (w=b_1\cdots b_L), there is a unique binary row (u) of length (L) whose successive rightmost finite-difference values are (b_1,\dots,b_L). This is the triangular invertible Pascal transform over F2 (a Zeckendorf/Ferrers-style reversible address, with the cut retained). Directly unfolding the adjacent difference sweeps gives
[
 D_{b_L}\cdots D_{b_1}(v)=\Delta^L(u\mathbin\Vert v).
]
Here the right-edge data of the binary prefix are the actual boundary symbols at the successive steps, not replacement independent bits.

If (w) contains at least (k) ones, (u) must contain a 1 at some index (j\ge k-1) (zero-based). Otherwise its rightmost (L-k+1) cells would all be zero, so its first (L-k+1) right-edge symbols would be zero and at most (k-1) symbols could be 1. Every one of the (k) output windows of length (L+1) contains this same indexed 1. By the apex lemma, no output can equal (G) for (G\ge2). Thus **each block of (k) ones lowers the entire cap by one**, regardless of zeros and the incoming vector. There is no independence assumption or choice of a different lift for each overlap.

After ((G-2)k) ones the cap is at most 2. One further 1 suffices for the terminal leading differences: each such apex, in the concatenation of the remaining binary prefix and the current vector, contains the whole binary prefix and therefore contains a 1. The apex lemma forbids 2. Later zeros also preserve terminal safety, since prepending 0 in the triangular representation merely retains the existing 1 in every terminal cone. This proves the upper bound.

## 2. Matching sharpness at powers of two

Let (k=2^r), start (v=(0,\ldots,0,G)), and read only 1s. All but the last lane stay binary. At time (t\ge0) lane (i<k) has value (\binom{t}{i}\bmod2) by Pascal recursion, with constant lane 0 equal to one. Lucas's rule says lane (k-1) supplies exactly one 1 per (k) sweeps, at (t=k-1\pmod k). Thus after ((G-2)k) sweeps the first (k-1) lanes are all zero and the last is exactly 2. Its terminal triangle is bad. For (k=1) use the constant boundary directly. Embedding the length-(h) construction in the first (h) lanes proves the lower bound for all (k).

## 3. Sharpness for cap three at non-dyadic horizons

Use (w=1^k). Modulo 2 each sweep is an invertible affine triangular map (diagonal 1). Choose the unique starting parity vector that gives the zero final parity vector, and realize each of its bits by 0 or 3. At time (k-1) every lane has odd parity: the only binary predecessor of the zero vector under (D_1) is the all-one vector.

Lane (k) at time (k-1) has not seen the binary boundary, so it is an absolute difference of values in ({0,3}); its odd parity forces 3. Lane (k-1) at time (k-1) includes the first boundary 1, so by the apex lemma it is not 3; its odd parity forces 1 (for (k=1) this is the boundary itself). Therefore the final lane equals 2. Every final lane is even, and the final vector is nonzero. Its divided-by-two binary leading-edge transform is invertible, so at least one terminal value is 2. This proves (R(3,k)>k).

## Implication for the prime-side recharge target

A known binary tail with (B) ones, and a common bound (G) on all incoming heights, certifies every sequence of (k) bounded future appends as soon as (B\ge(G-2)k+1). Crucially the requirement concerns the same tail and same endpoint, rather than independent parity phases. For an actual prefix of (m) prime gaps and cap (G=O((m\log m)^{0.525})) (Baker–Harman–Pintz), a reserve (B\gg m^{0.525+\epsilon}) buys a block of order (m^{\epsilon}/(\log m)^{0.525}) appends. Establishing such a reserve with sufficiently frequent actual replenishment remains a separate prime-side claim; this is not a proof of Gilbreath.

Historical transfers: the cap lemma is a staircase first-hit prohibition, the inverse edge transform is the marked Rule90/Zeckendorf address, and the sharp dyadic example is a Pascal tensor whose named final lane receives one pulse per clock. The power-of-four ladder gives identical exact bounds at all horizons (4^r), with the intervening (2\cdot4^r) also sharp.
