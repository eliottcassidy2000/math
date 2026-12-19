# One valuation operator for the floor-sum boundaries and the divisor balance

The archive already settles the three floor identities for all moduli: see [Arithmetic Braids II](../05-knowledge/results/arithmetic_braids2_20260917_floor_reciprocity.md) and the [odd-function floor law](../05-knowledge/results/collatz_mod6_20260917_floor_sums_odd_functions.md). This note retains the transfer behind their boundary counts and relates it to the **same exponent box** that gives the older [F=S+U classification](../05-knowledge/results/arithmetic_braids_20260917_divisors.md). Distinguish F (a number of divisors) from the cubic floor sum.

## The shared observer

Let n=∏p^a, and label a residue by its truncated valuation at each p, giving the box V_n=∏{0,…,a}. A label is the divisor gcd(x,n). Multiplication by an independent uniform residue gives a Markov operator P on the box. Locally, from state v<a, move to v+j<a with probability (1−1/p)p^(−j); move to a with the remaining probability p^(−(a−v)). State a is absorbing. Independence across primes gives a tensor product.

There are two different measurements of this box:
* The cubic measurement reuses **one** sample three times. Take the one-step state v then apply deterministic coordinatewise v→min(3v,a). The number reaching the top is R₃(n)=∏p^(a−ceil(a/3)), including the single zero residue. This gives the boundary R₃−1 for the cubic floor pairing and the inverse cubic rectangle.
* The product measurement takes **independent** samples. With s factors, n^s·(P^s)_(bottom,top) counts all product-zero tuples modulo n. Subtract n^s−(n−1)^s to exclude tuples with a zero coordinate. This gives Z_s, the retained boundary for the s-fold multiplication-table floor sum. At s=2 this is precisely the [Pillai gcd-sum correction](https://cs.uwaterloo.ca/journals/JIS/VOL13/Toth/toth10.pdf) already identified in the archive.

The bulk cancellation in either floor sum is the involution that negates one input or the shared odd input, with nonzero residues paired to sum n. The first and third user equations count the opposite inequalities k³≥ny and k³≤ny in a rectangle of width n−1 and height (n−1)(n−2). They add to its area **plus** the common boundary R₃−1. Thus over composites the cube/root identities survive exactly at squarefree n, while the product identity survives exactly at primes. A shared sample cubed is not the third power of the independent multiplication operator.

## Boolean eigenvalues, generalized divisor states

On functions of a local state, separate the constant from functions vanishing at the absorbing top state. The local nonterminal block at eigenvalue ρ_p=1−1/p is
```
K_p = ρ_p · (I−p^(-1)S)^(-1)
```
where S is the length-a nilpotent one-step chain. It has one rational Jordan block of length a: K_p/ρ_p−I is S times an invertible polynomial in S. The other local block is the constant at eigenvalue 1.

Consequently the distinct global eigenvalues are indexed by subsets I of the prime directions, and equal ∏_(p in I)ρ_p. They are distinct: for two different subsets, the largest prime in their symmetric difference occurs with a denominator at that prime that no smaller prime's factor can cancel. The generalized eigenspace for I has dimension ∏_(p in I)a_p. So the Boolean count is **2^r**, whereas the entire state count is **∏(a_p+1)**. The excess generalized directions, summed over eigenvalues, precisely measure the extra points outside the Boolean divisor cube. This equality compares dimensions, not a claim that a particular generalized eigenvector is literally a divisor.

This recasts the archive balance:
```
n=p       two one-dimensional sectors                       excess 0
n=p³      one fixed slot and one three-step Jordan block      excess 2
n=p²qr    four simple slots and four two-step blocks          excess 4.
```
For a nonsquarefree n, remove 1 and n in the full box, remove only 1 from its Boolean subcube, and keep all r prime directions: F−S−U = (dimension−number of eigenvalues)−(r+1). For squarefree composites the excess is zero but all r prime directions remain, so balance fails; for a prime no proper prime direction survives, so balance holds. This makes clear why p³ and p²qr satisfy the same divisor balance while storing the extra directions differently: one depth-three register versus depth-two registers repeated across two Boolean choices.

## An exact local Smith test

Before normalizing the transition probabilities, use the integer operator p^a P_p (one count per local residue). Its nonterminal block has Smith diagonal
```
(p−1) · diag(1, p^a,…,p^a)   [a slots].
```
After removing p−1, the upper triangular entries at offset j are p^(a−1−j). Keep the last column, and replace each preceding original column by itself minus p times the next original column, a unimodular column operation. The replaced columns become −p^a times single coordinate vectors away from the first row. The final column has first entry 1, so row operations clear its remaining entries. The terminal constant contributes a separate Smith slot p^a up to invariant-factor ordering. Thus the integral comparison loses whole depth-a packets, not just the number of rational eigenvalues.

For example the mixed p²qr divisor balance still remembers which prime is repeated after forgetting the three named primes' arithmetic. Its cube/root additive correction for both floors is exactly (p−1)/2, whereas in p³ it is (p²−1)/2. Their bilinear corrections are obtained by retaining a different trace of P, not from either of those labels alone.

This is the same type of distinction as the [prime-name versus prime-power innovation ledger](./gilbreath-nine-unpaid-prime-steps-and-zsigmondy-innovation.md), the [integer companion return](./companion-weighted-chart-exact-rank-one-and-return-torsion.md), and the [ten-letter balanced-divisor word](../05-knowledge/results/duck_primes_20260925.md). These three archive comparisons now have a concrete common rule: the marked state box, its Boolean indexing, and a measured boundary are not interchangeable. None is a primality or convergence algorithm.
