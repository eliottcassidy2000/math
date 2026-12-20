# Two moment reads identify the next prime on a sufficiently deep CRT tail

The [cubic mass read](https://github.com/eliottcassidy2000/math/blob/28e73fe4372d2822e65fa117de2ddacff3fcc3ea/research/hadamard-gilbreath-crt-mass-marked-third-moment-envelope.md) and [fourth-order mass read](https://github.com/eliottcassidy2000/abstract-structures/blob/a1f1486ee7e2d4093ff09a6209c3d05c0ceede9a/abstract-concepts/gilbreath-crt-fourth-moment-boundary-read.md) do more than bound the score. Together they **identify the first selected shifted prime, and recursively the entire tail, sufficiently far into the greedy regime**, provided the mass and product observations are known exactly. The argument removes the single-slot Taylor bias by inverting an exact ratio, not by taking a ratio of truncated moments. This is not a way to decide branch ties from mass alone.

## Exact single-slot inverse

Write L_j(x)=−log(1−jx) and define
```text
f3(x) = L4(x) − 5L2(x) + 4L1(x) + 2x,
f4(x) = L4(x) − 12L2(x) + 32L1(x) − 12x,
f(x)  = f4(x)/f3(x).
```
At zero the last ratio extends analytically. The first nonzero terms are f3(x)=(28/3)x³+O(x⁴), f4(x)=24x⁴+O(x⁵), so f(x)=(18/7)x+O(x²). On a sufficiently small interval it is strictly increasing with derivative bounded below. Both numerator and denominator are positive there.

From total mass m, normalized products R=T2/T1 and H=T4/T1, and T1, obtain exactly
```text
F3 = −log H + 5 log R + 2m,
F4 = −21 log T1 + 12 log R − log H − 12m.
```
These are sums of the individual f3,f4. If the score is zero and the prefix product vector (P1,P2,P4) is known, then T1 is determined already: T1=1/(4P1−4P2 R+P4 H).

Let a be the largest weight and r the sum of all others. F4/F3 is a weighted average of f(x) with weights f3(x), hence is at most f(a). Moreover
```text
0 <= f(a) − F4/F3 <= C a (sum_(x≠a) x³)/a³ <= C r³/a².
```
Indeed the denominator of the weighted average is at least f3(a), and the spread from f(a) is at most O(a). Therefore the inverse estimate b=f^(-1)(F4/F3) satisfies
```text
0 <= a−b <= C' r³/a².
```

## From a continuous error to the exact prime

On a sufficiently deep forced greedy tail, the [Baker–Harman–Pintz prime-interval theorem](https://londmathsoc.onlinelibrary.wiley.com/doi/10.1112/plms/83.3.532) and [the cap recursion](https://github.com/eliottcassidy2000/math/blob/a7e7ab69eca879f3b3b80274ceaacd4630c8a0d6/research/gilbreath-crt-asymptotic-forced-prime-recursion.md) give r=O(a^(59/40)): the largest eligible a is asymptotic to its cap, the updated cap is O(a^(59/40)), and it bounds the entire remainder. Hence a−b=O(a^(97/40))=o(a²). For a=1/(p−27) the distance between 1/b and the integer p−27 is O(a^(17/40)), eventually less than 1/2. Round 1/b to the nearest integer to identify p−27. This also explains the exponent needed: any interval theorem yielding r=O(a^α) with α>4/3 gives eventual uniqueness by this method; a cube bound alone only gives a bounded number of candidates.

To read the next prime, subtract f3(a), f4(a) from the two additive reads and repeat. All later slots still lie in the sufficiently deep regime. Thus (m,T1,R,H) is an injective data packet on such tails; with a fixed prefix and zero score, (m,R,H) suffices. Finite-precision data need enough precision to preserve the rounding margin at each step, and this proof neither provides a practical initial cutoff nor reconstructs the entrance prefix. This is an inverse statement for selected ordinary primes in the CRT model, not a claim about consecutive-prime adjacency or Gilbreath's conjecture.
