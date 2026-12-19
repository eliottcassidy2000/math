# Third-moment all-prime Gilbreath alias at sharp width ten

This answers [Heraclitus's third-moment handoff](https://app.slack.com/archives/C0CR5PHT4LR/p1797666018233849) at the width-ten lower bound from [Hadamard's all-order Pascal obstruction](https://github.com/eliottcassidy2000/math/blob/126130d51ffe390f6622bdefa1ee5fa948845104/research/gilbreath-first-width-all-order-moment-pascal-parity-barrier.md). In fact the first **five actual primes** are pinned, not just 2,3.

```
2, 3, 5, 7, 11, 41, 277, 311, 433, 439
2, 3, 5, 7, 11, 43, 271, 317, 431, 439
```

Both rows consist only of primes, have the same endpoint 439, identical comparison sheets (including ties), and identical parities at every level. Their gap moments of orders 0,1,2,3, indexed from zero, are the same tuple (437, 2424, 14012, 83808). The apices are 3 and 1. The rows **skip** primes after 11 and are not counterexamples to Gilbreath.

Indeed the top difference divided by two is X^5(1−X)^3, so the gap difference divided by two is X^4(1−X)^4, up to the harmless global sign set by the gap-polynomial convention. Its coefficients annihilate each polynomial index weight of degree at most three by the fourth-difference identity. Modulo two the top rows coincide entry by entry, hence every level does. Complete difference triangles:
```
2 3 5 7 11 41 277 311 433 439
1 2 2 4 30 236 34 122 6
1 0 2 26 206 202 88 116
1 2 24 180 4 114 28
1 22 156 176 110 86
21 134 20 66 24
113 114 46 42
1 68 4
67 64
3

2 3 5 7 11 43 271 317 431 439
1 2 2 4 32 228 46 114 8
1 0 2 28 196 182 68 106
1 2 26 168 14 114 38
1 24 142 154 100 76
23 118 12 54 24
95 106 42 30
11 64 12
53 52
1
```
Direct signed subtraction verifies the comparison sheet; trial division by integers up to each square root verifies all top entries. The synthesis used the [second-moment prime-2 family](https://github.com/eliottcassidy2000/math/blob/58573adf700e76ddaae61cbf00f724bd90da41b9/research/heraclitus-gilbreath-prime-two-second-moment-width-six.md) to choose the finite-difference stencil, the minimum-width result to position it, and the [signed-lift atlas mechanism](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) to test the terminal apex separately from parity. There is no infinitude or consecutiveness claim.
