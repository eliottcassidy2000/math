# Why the floor defect of 15 meets the prime 23

Fix the order of the three floor counts. For odd $n\ge3$ let $T=(n-1)(n-2)/2$ and use
$$
 A_n=\sum_{j=1}^{n-1}\lfloor j^3/n\rfloor,\qquad
 C_n=\sum_{i,j=1}^{n-1}\lfloor ij/n\rfloor,\qquad
 B_n=\sum_{y=1}^{2T}\lfloor\sqrt[3]{ny}\rfloor .
$$
The normalization giving 32 is $\Delta(n)=4C_n-A_n-B_n$. The bilinear count's own excess over its prime polynomial is 8 at 15. These quantities differ.

## A defect which identifies one odd modulus

Use the [paired floors](../../../research/torus-eleven-cycle.md#2-keep-the-pairs-in-the-three-floor-sums) or the [unimodular divisor board](../../../research/gauss-floor-reciprocity-divisor-balance-unimodular-board.md). Pairing $j$ with $n-j$ gives
$$
 \Delta(n)=\sum_{j=1}^{n-1}\left(2(\gcd(j,n)-1)-\mathbf1_{n\mid j^3}\right).
$$
The paired product rows give $T+\gcd(j,n)-1$, and the two other readings together give $4T+2\mathbf1_{n\mid j^3}$. Each summand is nonnegative. At 15 the nonunit rows are four of gcd 3 and two of gcd 5. No nonzero cube vanishes. Thus
$$
 (A_{15},C_{15},B_{15})=(728,645,1820),\qquad \Delta(15)=2(4\cdot2+2\cdot4)=32.
$$

**In fact 15 is the only odd modulus with this defect.** A proper odd multiple $rn$ strictly increases the sum. For the injected indices $rj$, the gcd is multiplied by $r$, which adds at least four before subtracting at most one extra cube indicator. All other summands are nonnegative. For distinct odd primes $p,q$ we have $\Delta(pq)=4(p-1)(q-1)$, by separating the two nonunit types. Its minimum is 32 only at $3\cdot5$. For a prime square $\Delta(p^2)=(p-1)(2p-3)$ since all nonunits have vanishing cube. The values at 9 and 25 are 6 and 28, and at 49 already 66. Higher powers are excluded by $\Delta(27)=48$ and $\Delta(125)=328$ or by monotonicity from the square. Primes have zero defect.

The distinct-semiprime formula gives a second characterization. Its defect is a power of two exactly when **both primes are Fermat primes**. Each $p-1$ must be a power of two and its exponent must itself have no odd divisor greater than one. Although each prime admits a constructible polygon, their combined table admits no single power of doubling that gives a quarter-turn. Indeed for a Fermat prime $2^{2^j}+1$ the order of two is $2^{j+1}$, with different exponents for the two primes. Apply the [common-exponent test](FRUIT.md#real-and-imaginary-copies-of-the-two-signed-maps). At 15 the three-table already fails individually.

## From the prime 17 to the first square-sum cycle

For prime $p=2r+1$ the three counts divided by $T$ are
$$
 (A_p/T,C_p/T,B_p/T)=(r+1,r,3r-1).
$$
The first two are consecutive. By [Mihăilescu's theorem](https://doi.org/10.1515/crll.2004.048), requiring both to be nontrivial perfect powers forces the first row below.

| $p$ | $T$ | $A_p/T$ | $C_p/T$ | $B_p/T$ |
|---:|---:|---:|---:|---:|
| 17 | 120 | 9 | 8 | 23 |
| 23 | 231 | 12 | 11 | 32 |

The two initial ratios are $2+7$ and $3+5$, with adjacent products 14 and 15, and the third is their common shifted product. At 23 the first two ratios read the remaining parent pair $(1,11)$ as sum and product. See [the parent calculation](../moore57_eleven_20261227/SWITCHES.md). The next output $32=\Delta(15)$ is also the first [square-sum Hamiltonian cycle threshold](SQUARES.md#where-32-uses-both-sides-of-the-prime-quartet). This is an exact chain of equalities with specified changes of variable.

The odd-input rule $3r-1$ applies dynamically only at the second step, $11\mapsto32$. In the first row $r=8$ is even. Conversely $3r-1=2^k$ gives $r=(2^k+1)/3$ for odd $k$. For the shortcut with the minus sign the odd input then takes $k$ successive steps to 1, one combined step and $k-1$ further halvings. The modulus $p=2r+1$ need not be prime, as $k=7$ gives 87. In the [unit-rise ramp](FRUIT.md#the-unit-rise-ramp-and-a-fruit-test-for-smoothing) 32 is the end of the rising interval $[16,32]$ and start of the plateau $[32,64]$. None of these coincidences is being used as a graph-existence axiom.
