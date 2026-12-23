# Six-chart CRT gluing survives every mixed 3-power/5-power circle

Ordered session 215/223 · directory 000174-random-3cnf-hard-for-res-parity (manifest-only scope). Independent extension of the pure 27/125 caps, testing the user’s common-prime gluing theme.

Let k=3^a5^b with a,b≥1. At the primitive third-root factor the three-row translation bank has upper bound six by 171; all other primitive factors must be tested on the SAME shifts, not independently. The following explicit six translations attain the upper bound simultaneously for every a,b:
(0,0),(0,1),(1,0),(1,8),(8,1),(2,2).
Each triple determinant of columns (1,t^x,t^y) is a nonzero polynomial over F₂ of degree≤16. This list certifies all twenty determinants for the lexicographically ordered triples of the displayed pairs, as hexadecimal bit masks (bit i means coefficient of t^i):
5,5,303,f,303,5,f,10004,50a,50a,303,303,5,10302,500,606,10302,606,500,10004.

Only root orders d=3,5,9,15,45 can have irreducible factor degree≤16 among d=3^i5^j>1. Indeed ord_(3^i)(2)=2·3^(i−1), ord_(5^j)(2)=4·5^(j−1) when the exponent is positive, and mixed orders have the lcm of those two degrees. The roots of order 27 or25 already have degree18 or20. The exact cyclotomic polynomials Φ_d reduced mod2 for the five remaining orders have hex masks
d=3:7; d=5:1f; d=9:49; d=15:1bb; d=45:1209209.
For every displayed determinant D and each of these five masks, gcd(D,Φ_d)=1 in F₂[t]. This is an exact finite Euclidean algorithm certificate (XOR subtraction for polynomial division). Larger-degree factors cannot divide a nonzero degree≤16 polynomial. Hence the same six charts work at all mixed root orders and all powers simultaneously. Each triple recovers the switching quotient by the normal-space criterion of 170.

Consequently 3^a widths give six, 5^b widths ten, mixed 3^a5^b recover precisely six. This sharp mixed-family result is stronger than claiming the separate prime caps can be assigned independently: the mixed roots are explicitly checked. The choice of 8 shifts is the old {2,4,8} sandwich echo inside an exact 3/5 gluing witness; old 27/125 geometry and prime-order CRT consistency now have a common explicit chart bank. No conjecture about primitive prime distribution or absolute shtuka follows.