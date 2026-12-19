# The first full carry has length at most the larger marked scale plus a constant

Use the [exact four-suffix congruence](https://github.com/eliottcassidy2000/math/blob/621d75ae9f8c1a93590b88bd5a66c63997fe444b/research/chan-pak-sevenfold-no-quarter-power-collisions.md). In a sequence of near-sharp sevenfold collisions, h is the reduced gap exponent, s the common low-bit width, and J the carry parameter defined there. If h,s tend to infinity then necessarily
```
J ≤ max(h,s) + O(1).
```
Unlike the quarter-power argument this does **not** assume their difference stays bounded. Together with the compulsory error terms, it excludes trying to buy a reversal much longer than both marked scales by choosing the carry position alone.

## Proof

If this fails, take a subsequence with J−max(h,s)→∞. Write X=2^J, e=h+1+s, and use the necessary congruence
```
X+1 | N = 62·2^e + 62·2^s −18·2^h + K,
K=9+6(c₀−η).
```
Here K belongs to a fixed finite set of odd integers. Let A=62·2^s−18·2^h. Uniformly over integer h,s there is an absolute c>0 with |A|≥c·2^max(h,s): after dividing by the larger power, the two coefficients cannot cancel, since 62/18 is not a power of two. Also |A|=o(X).

If e≥J, then e<2J eventually, so the representative R=−62·2^(e−J)+A+K has absolute value o(X). Indeed e−J=min(h,s)+1−(J−max(h,s)) is below min(h,s) by a growing amount. The first term is o(|A|), so R is nonzero. This cannot represent zero modulo X+1.

If e<J and J−e→∞, then N=o(X) and is nonzero: 2^e/2^max(h,s) tends to infinity because min(h,s) does. If e<J with q=J−e bounded, pass to fixed q and write 62=q₀·2^q+R₀, 0≤R₀<2^q. The representative is R₀·2^e+A+K−q₀. If R₀>0 it stays a positive proportional distance from both endpoints 0 and X. If R₀=0, only q=1 is possible; the representative is nonzero by the uniform bound on A and has magnitude o(X). All cases contradict the congruence.

This is a necessary restriction, not a construction or an improved exponent for the optimal error. The remaining configurations have at least one marked scale close to, or above, the carry length; their cancellations have to be treated separately.
