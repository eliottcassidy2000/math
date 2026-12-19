# Split depth at the sharp cube-root jump

Use the [exact sharp-jump families](https://github.com/eliottcassidy2000/math/blob/7a65ae8ec2e17dc1942b59f3fa77421914ca5c13/research/riemann-pollock-sharp-cube-root-center-repairs.md). The forbidden old shell in each family can carry arbitrarily high powers of 7, 13 and 127 simultaneously. It can also carry 19 to arbitrary depth in the tetrahedral family, whereas **19 is impossible at the sharp asymptotic constant in the octahedral chart**.

First, asymptotic equality forces the displayed polynomial family, not just a similar height. In the tetrahedral case the integer C_T/b is ≤108 and tends to 108 if the ratio tends to the sharp constant, so is eventually exactly 108. The octahedral quotient is likewise eventually 432. Then in each case the minimum intercept forces the unique v=1. Write the resulting old center as A_c(d)/54, where A_c(d)=d(56d²+36d+c), c=16 for tetrahedral and c=19 for octahedral. For p∤54 the old norm vanishes modulo p^e exactly at zeros of
`G_c(d)=28A_c(d)²−24·54 A_c(d)+48·54²` modulo p^e.

The following entries are (d modulo p, G′ modulo p):
```
p       tetrahedral     octahedral
7          (1,3)           (3,3)
13         (9,11)          (11,1)
127        (53,49)         (36,107)
19         (8,14)          none
```
Each displayed root lifts uniquely to all depths. The Chinese remainder theorem combines the lifted roots with d≡0 mod 54, giving actual integral chart repairs. For c=19 at p=19 there is no root: modulo 19, A_c(d)=−d²(d+2) and G_c(d)=9(A_c(d)−1)(A_c(d)−10), so the two required values of A_c are 1 and 10; the 19 residues of −d²(d+2) omit both (its image is {0,2,3,4,6,9,11,12,13,15,16,17,18}). The gcd condition on 54 is automatic at all named primes.

This is compatibility between two exact mechanisms on one shell family, not arbitrary-prime compatibility or a general Pollock representation.

## Gap to the next possible scale

The obstruction at 19 actually rules out every jump smaller than a fixed square-root scale for the octahedral chart. For either solid law, write b=a+d, T=56d+12, U=112d²+48d+48, L=r+9s and K=C_T/(3b) or C_O/(12b), using the [sharp-jump derivation](https://github.com/eliottcassidy2000/math/blob/7a65ae8ec2e17dc1942b59f3fa77421914ca5c13/research/riemann-pollock-sharp-cube-root-center-repairs.md). If 1≤d≤√b/200, then K≤110d³/b, so the height identity and positivity give
`bL ≤ D = 2bT−U+K ≤ 2bT+K`.
In particular K/b<1, L≤2T (integer), and L≤136d. Comparing the two deficit formulas,
`2b |L−T| ≤ L²+U+K ≤ (136²+208+110)d² < 2b`.
Thus L=T exactly throughout this interval, not merely along a cube-root sequence. The resulting quadratic 144−216v+84v² must be strictly below 48 because K>0; its only such integer input is v=1. Therefore the sharp polynomial family exhausts **all** repairs up to √b/200. Since its octahedral branch has no mod-19 root, a forbidden old shell divisible by 19 cannot be repaired at an octahedral center with 0<d≤√a/200. This does not prove existence of a square-root-scale repair.
