# Boundary feedback on the binary Gilbreath packet has a two-by-two rank test

[Neményi's equal-trace involution](https://github.com/eliottcassidy2000/each-problem/blob/ac24f444382419479c35c17e42caadccc481221d/gilbreath/equal-boundary-trace-involution-and-width-parity.md) sets terminal R equal to incoming C. The same packet equation has a closed rank test for every fixed convolution R=h(t)C, including a strictly delayed response, a delayed correction to equality, or a response with arbitrary finite memory. This counts compatible binary traces; the real prime tape does not freely choose them.

## Reduction to an invariant coordinate

Let z=1+t, σ(t)=t/z, u=t²/z, a=L+1 and U_a C=z^(−a)C(σ(t)). The normalized equation over F₂[t]/(t^T) is
```
(U_a+h) C = z^(−L) B(1+t).
```
As in the equal-trace case, put a=2k+ε and multiply the equation and unknown by z^k. This replaces U_a by U_ε and leaves h unchanged. Work over the power series ring O=F₂[[u]]. The two elements 1,t are a basis: u^j and tu^j have distinct leading powers 2j and 2j+1, giving existence and uniqueness by successive subtraction. Here σ fixes u, takes t to t+u, and t²=u(1+t). Write h=A(u)+tB₁(u).

The matrix M of U_ε+h in (1,t) is:
```
ε=0: [ 1+A       u(1+B₁)       ]
     [ B₁        1+A+uB₁       ]

ε=1: [ 1+u+A     u²+uB₁        ]
     [ 1+B₁      1+u+A+uB₁     ].
```
These follow by applying U_ε and multiplication by h to the two basis elements. Both have determinant 1+N(h), with N(h)=h·h(σ(t))=A²+uAB₁+uB₁². Thus the rank sensitivity is a norm calculation, not just parity of the starting width.

## All durations

Let n=floor(T/2), m=ceil(T/2), v=v_u, and v(0)=∞. The quotient of O² by t^T is by the relations u^m e₀,u^n e₁. The codimension of the image of M in that quotient is the length of the quotient presented by the two columns of M and these two further relations. Its valuation is the minimum of the 2-by-2 minors (the added relations guarantee finite length). Explicitly the binary nullity is
```
min{ v(1+N(h)), T,
     m+min(v(M₂₁),v(M₂₂)),
     n+min(v(M₁₁),v(M₁₂)) }.
```
A right-hand side can be tested by the same two-row presentation; when it passes, the compatible incoming words number 2^nullity. When T≤L, the right-hand side ranges uniformly over all T-bit jets for a uniform suffix, so the feasible fraction is 2^(−nullity). Nothing about uniformity or realizability is assumed for consecutive primes.

At even T=2n and a unit h, the two Smith exponents over O are s and v(1+N(h))−s, allowing ∞, where s=1 when B₁(0)=ε and s=0 otherwise. Indeed if B₁(0)≠ε the lower-left entry is a unit; otherwise the upper-right has valuation exactly one and every entry is divisible by u. The nullity is the sum of the two exponents capped at n. A strict delay h with h(0)=0 instead has invertible M: the constant diagonal is one and the constant upper-right is zero. Every suffix then has exactly one candidate pair, still subject to the integer carry guard.

For h=1 this gives the original width-parity jump. With h=1+u the norm is 1+u². At T=8 **either width parity now gives exactly four candidates for a feasible suffix**, versus 16 or 32 for equality. The even-T spectra for the two parity choices are (0,2) and (1,1); their sum agrees, but the digit profiles do not. This small-memory perturbation removes the parity jump in total rank at duration eight, without changing the old width.

## Replay

Checked all 9,198 triples 1≤L,T≤9, h any binary T-jet. Build the original finite T-column map by taking the i-th column to be t^i(z^(−L−1−i)+h) mod t^T. Compare its F₂ rank to T minus the minimum formula. To get A,B₁ from a truncated jet, eliminate in the triangular basis 1,t,u,tu,… and record the even/odd coefficients. All groups and guards here are for the binary transport; no infinite supply of eligible prime cuts is inferred.
