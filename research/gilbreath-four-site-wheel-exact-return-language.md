# Exact return language on the four-site Gilbreath wheel

The [two-tile wheel](https://github.com/eliottcassidy2000/math/blob/1a3755526848d687c1378fb819140246201089c0/research/weil-gilbreath-two-return-tiles-survive-every-finite-odd-wheel.md) used the transfer (x,y)→(x+y,y+σ), σ∈{−1,+1}, starting from (−2,0) and keeping x in {−2,−1,1,2}. Those four x values are units in every odd modulus. The exact first-return language in this four-site corridor is
```
+--+
++--- (++--)^j -++     j=0,1,2,...
```
with no spaces in the sign strings. Each first return has length a positive multiple of four, with exactly one word at every such length. Therefore **exactly 2^(m−1)** full returns of length 4m survive in this corridor: their unique cutting times identify a composition of m. The square-root characteristic equation from just the two shortest tiles understates the growth; the all-length per-sign base is 2^(1/4).

## Recurrent graph and the missing loop

Deleting states not able to reach the initial state gives this complete directed graph, with labels shown:
```
(-2, 0) +→ (-2, 1)
(-2, 1) -→ (-1, 0)      +→ (-1, 2)
(-1, 0) -→ (-1,-1)
(-1, 2) -→ ( 1, 1)
( 1, 1) -→ ( 2, 0)
( 2, 0) -→ ( 2,-1)
( 2,-1) +→ ( 1, 0)     -→ ( 1,-2)
( 1, 0) +→ ( 1, 1)
( 1,-2) +→ (-1,-1)
(-1,-1) +→ (-2, 0)
```
For completeness one can enumerate states among the four x values and −4≤y≤4: at any state of a return, including the initial and ending state, y is the difference of two successive corridor coordinates, or is zero at the end. Delete edges leaving the corridor, then remove states not reachable from the start or not able to return. Exactly the displayed ten states remain. The long branch has a repeatable four-step loop at (2,−1) before it finally exits. This makes the first-return generating function z⁴/(1−z⁴), and the full return generating function, including the empty word, (1−z⁴)/(1−2z⁴). Direct transition counts through sign length 128 agree.

## Positive lift with bounded heights at any string length

Let Q≥3 be odd. On sign step i, starting at zero, set G_(i+1)−G_i=σ_i(1+Q·1_[i odd]). Each first return separately balances the signs on both parities. In the short tile this follows by reading its four signs. The long tile with j=0 has the same property, and every extra four-step loop starts at a fixed parity and balances both parities. Before resetting at a tile boundary, the two partial sums (sum σ_i, sum over odd i σ_i) are jointly between (−2,−1) and (2,1), inclusive, with both endpoints attained by the long tile. For example the repeatable loop starts at (−1,0) in these coordinates and visits (0,1),(1,1),(0,0),(−1,0). Thus G_0=2Q makes all half-gaps lie in [Q−2,3Q+2], independently of the length. It is the least positive multiple of Q guaranteeing positivity for every return in this particular alternating lift.

As in the two-tile construction, start the prospective prime tape at P_0≡−4 mod Q and use P_(i+1)−P_i=2G_i. Its residues are twice the x coordinates, because G_0=0 mod Q and the signed increments are σ_i mod Q. All pass the wheel. The row B_i=|G_(i+1)−G_i| alternates 1 and 1+Q, so its following row is exactly Q everywhere; it does not collapse to zero. The same finite hole-blocking and Dickson argument applies to each complete return separately if Q includes all odd primes up to the number of prospective primes. This construction does not assert positive realization on actual consecutive primes unconditionally and does not resolve their leading-one boundary.

The [Rule-30 nested tournament tower](https://github.com/eliottcassidy2000/math/commit/dbb31b6cb145310355dc126e2c695b99e7844b1f) likewise needs the internal state to be kept when a recursive step is repeated. Here the proof transfer is limited to reading the marked return before projecting to its length: forgetting the internal repeat loses an entire family of primitive returns. The coincidence of four corridor sites and four-step loops is scoped to this transfer graph, not an identification with tetrads in the tournament tower.
