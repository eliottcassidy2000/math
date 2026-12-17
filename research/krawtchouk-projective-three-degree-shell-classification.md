# Common-amplitude Krawtchouk shell aliases

For dimension m≥4 set u=m−2j. The joint projective shell read at weights 2,3,4 is [A:B:C], where A=2!K₂, B=3!K₃ and C=4!K₄ are as in the [quartic shell census](https://github.com/eliottcassidy2000/math/commit/378815c3e28be43b37169393d5e0720f3027797c). With an unknown common nonzero amplitude, this read has exactly one possible nonsingleton fiber: the addresses among u=0, ±sqrt(3m−2) that belong to the shell lattice. It exists iff 3m−2 is square; then it has size three for even m and two for odd m.

If A=0 only u²=m is possible and the two signs of u have the same nonzero C but opposite nonzero B. Otherwise normalize by A:
```
B/A = u − 2(m−1)u/(u²−m)
C/A = u²−5m+8 − 2m(m−1)/(u²−m).
```
For u≠v with different squares, equality in the second line forces (u²−m)(v²−m)=−2m(m−1). The difference in the first line divided by u−v then equals −uv/m. Thus one address is zero and the other has square 3m−2. For distinct addresses with equal squares, the odd channel vanishes iff that same square condition holds. Conversely all three addresses give the normalized values (0,−3(m−2)). The square root is automatically of the same parity as m; only even m includes the central shell.

At m=66 (order 13) the projective ambiguity is precisely j=26,33,40, not the pair of quartic holes. With positive amplitude instead of arbitrary signed amplitude, the sign of A separates the central address but still leaves the two outer addresses. A marked weight-one read breaks this remaining collision. Indeed adding it also resolves the signed-amplitude triple since K₁/A is zero at the center and has opposite nonzero values at its two companions. No prime occurrence is claimed.
