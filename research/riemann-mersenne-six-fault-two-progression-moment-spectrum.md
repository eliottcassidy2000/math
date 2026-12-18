# Two progression faults: exact six-edge survivors after positional checks

On an odd clock m≥5 with N=2^m−1, keep the [endpoint and signed layer registers](https://github.com/eliottcassidy2000/math/blob/5389b502d8251c92824fd4ed527d09fa8315f18a/research/littlewood-mersenne-marked-pair-syndrome-and-three-faults.md). Consider just six distinct faulty edges forming two edge-disjoint progression triangles, with constant sign on each. These are all invisible to the original pair checks and to [total parity](https://github.com/eliottcassidy2000/math/blob/eda9916a0c4040dae624a01fbe437f2ee0b4b658/research/riemann-mersenne-positional-checksum-degree-two-barrier.md). The [linear positional check](https://github.com/eliottcassidy2000/math/blob/c7decf3464ce5ffd8872e460e19bc514b30d1676/research/hardy-mersenne-four-fault-positional-check-exact-modulus.md) mod N leaves exactly **N(2m²−m)−7m** such signed patterns. For prime N a quadratic check cuts this to
```
2m · #{d=1,…,m−1 : −(1+4^d) is a quadratic residue mod N}.
```
In particular, 31 sites give 1,360 after the linear check, and 20 after both positional checks. At 127 sites the numbers are 11,508 and 56. This does not classify six-edge patterns that are not two progression triangles.

## Counting the linear survivors

A triangle with starting address x and step A=2^i has named starts (x,x+A,x). Put c=x+A/3 modulo N. Its linear sum is 3c. Since 3 is invertible for odd m, for each first triangle and each candidate second layer there is exactly one second start satisfying c′=±c, according to the signs. Two edge-disjoint triangles share at most one vertex, so their decomposition is identified by the six named edges; no pattern is counted from another decomposition.

For opposite signs, c′=c. Equal layers would give identical triangles. If B=2A, the only possible overlap is a B-edge with positive start y or y+B equaling x. Neither is possible because y=x−A/3, and A and 5A are units modulo N. The case A=2B is symmetric, and non-neighboring layers cannot share an edge. Assign the first triangle the positive sign, giving Nm(m−1) patterns.

For equal signs, c′=−c. For each identical-layer pair there are exactly three forbidden translated starts (y=x,x+A,x−A); for each ordered neighboring-layer pair exactly two; for other layers none. These exceptions are distinct because 2 and 3 are units. Thus the ordered count is Nm²−3m−4m. Dividing by two for unordered triangles and multiplying by two for the common sign cancel, yielding the stated total.

## The quadratic survivors

A triangle's quadratic start sum is 3c²+2A²/3. With opposite signs and identical c the difference is nonzero for distinct layers, since 2 has odd order m modulo N. With equal signs the condition is
```
9c² = −(A²+B²) mod N.
```
For prime N≡7 mod 8, equal-layer choices cannot pass because −2 is a nonsquare; for other layers the right side is nonzero because −1 is nonsquare. Divide by A² and group by d=j−i. Neighboring-layer overlap does not spoil the count: for B=2A the two possible overlaps yield 9c²+(A²+B²) equal to 21A²/4 or 45A²/4, neither zero at prime N≥31. Each square test gives two roots. Again the ordered/signed factors cancel.

It follows that a quadratic checksum together with the linear one and total signed fault sum mod 5 detects the entire two-progression family: opposite signs are caught by the quadratic, and equal signs change the total by ±6. This is a restricted six-site report-fault result, not a positive packing repair or a claim about the other six-edge configurations. The quadratic-residue gate is structurally distinct from the [even-clock displacement bias](https://github.com/eliottcassidy2000/math/blob/215daf92d4c659eb2f81380655ed3d7fe639b41b/research/hardy-even-mersenne-single-displacement-full-cost-law.md), despite both using signed cyclic offsets.
