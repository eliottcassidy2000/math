# Sharp six-run width in the Rule 210 frozen carrier

Extend the [two- and four-run carrier classification](https://github.com/eliottcassidy2000/math/blob/f6b37f0a015de8217291221fedb99e88656e1ff6/research/wolfram-rule210-complete-two-run-ancestry.md). In the same frozen-block carrier, a degree-D polynomial with constant coefficient 1 gives physical span at least 2D+1, attained by choosing the frozen block to have length one. Its Hamming weight is the number of runs. The additive control condition for depth d is divisibility by (1+X)^d.

For **exactly six runs** the minimum degree is 5 at d=1 and 6 at d=2,3. For d≥4 write d=T+e with T the largest power of two at most d. The exact answer is:

| Range | Minimum degree | Minimum physical span |
|:---|---:|---:|
| e=0 | T+2 | 2T+5 |
| 1≤e≤T/2 | 2T | 4T+1 |
| T/2<e<T | 2T+2 | 4T+5 |

Unlike the four-run case there is a jump immediately after each dyadic depth, and a second, two-degree jump halfway through the interval. This only claims the minimum inside the stated carrier.

## Three pairs, with exactly one or three far pairs

Divisibility by (1+X)^T=1+X^T requires an even number of exponents in each class modulo T. For any candidate of degree less than 3T, each class has at most three slots, so six exponents comprise exactly three pairs in three different residue classes. At e=0, occupying three classes in two layers takes degree at least T+2; take (1+X^T)(1+X+X²).

For e>0, divide by 1+X^T. A pair of exponents separated by T contributes one monomial to the quotient; modulo (1+X)^e, that monomial is congruent to X^r for its residue r mod T since X^T≡1. A *far* pair separated by 2T contributes X^r(1+X^T), which vanishes in this quotient. Evaluation at X=1 demands an even number of surviving monomials. Thus there are either one or three far pairs. Any far pair forces total degree at least 2T.

With exactly one far pair, the surviving two monomials have distinct residues r,s. The extra divisibility holds iff 2^v₂(|r−s|)≥e. For 1≤e≤T/2 let U be the least power of two at least e. Use the far pair at residue zero and the short pairs at residues 1 and 1+U:
```
(1+X^(2T)) + (1+X^T)(X+X^(1+U)).
```
Degree is exactly 2T, since T≥4 and 1+U<T. If e>T/2 the two short pairs cannot work: their residue difference is strictly less than T and its largest possible two-power divisor is T/2. Three far pairs then force degree 2T+2, attained by (1+X^(2T))(1+X+X²). In all cases the construction has degree less than 3T, so no larger-degree candidate can improve it.

At depth 1 any six-term polynomial needs degree at least 5 and the six consecutive exponents work. At depths 2 and 3, degree 5 would require all six consecutive exponents, producing odd counts in both residue classes mod 2. Degree 6 works at both depths by using all exponents from 0 through 6 except 3: expanding X=1+Y shows the coefficients of Y⁰,Y¹,Y² vanish. The direct finite scan gives degrees `5, 6, 6, 6, 8, 8, 10, 10, 16, 16, 16, 16, 18, 18, 18, 18, 32, 32` for d=1,…,18.

This is an additive-control run calculation only. It does not concern inversion of the nonlinear Rule 30 generator or determine the fixed-seed center.
