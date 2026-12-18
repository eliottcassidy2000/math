# Two positional statistics force a joint hole at arbitrary large prime radices

The [four-column balanced hole](https://github.com/eliottcassidy2000/math/commit/6e4f8d351f736d35b72d8fbfa2ec582da3c4e48a) keeps the full histogram but varies the digit base to reach arbitrary large prime radices. Here the base stays fixed, and the sole extra read is the *sum of the positions of the ones*. No sparsity mask is imposed. The price is visible: the position sum is extremal to within two, so the resulting fiber has just two words.

## The exact two-word fiber

Fix a base b divisible by 6, an upper length k, and h ones, where 2≤h≤k−2. Set m=k−h. The maximum position sum is the sum of m,...,k−1. Demand a deficit of exactly two. In increasing order of the one positions, the displacements to the left from m,...,k−1 are a weakly decreasing nonnegative sequence summing to two. Conversely either partition of two gives a legal sequence. Thus the fiber consists of exactly A and B, differing only at positions m−2,...,m+1 by 1001 versus 0110 in increasing position order. Their values differ by
```
A−B = b^(m−2)(1+b^3−b−b²) = b^(m−2)(b−1)²(b+1).
```
This works for an exactly balanced histogram at any even length.

## Both first-power prime marks pass separately

Choose any distinct primes p,q>b^4, and write D=(b−1)²(b+1). For n_U=b^t U+S the difference Δ=n_A−n_B equals b^(t+m−2)D. Neither mark can pass on both words, since p,q do not divide Δ. To make all four candidate numbers n_A,n_A+2,n_B,n_B+2 simultaneously units at p and q, it suffices that
```
Δ mod p is not 1 or −1;     Δ mod q is not 1 or 3.
```
This follows by assigning n_A≡−1 mod p and n_B≡−3 mod q. Each local restriction excludes at most two exponents in **any** five consecutive t's: the orders of b at p and at q are at least five, as neither divides any b^j−1 for j≤4. So take one admissible t among the first five integers with b^t>18pq+2.

Choose S₀ in [0,6pq) by CRT to give those marks and S₀≡5 mod 6. The three choices S=S₀+j·6pq with j=0,1,2 protect the exact first powers: at most one j is bad mod p² and at most one j is bad mod q². In all cases S+2<b^t, so the carry stays in the common suffix. Thus A alone passes p∣n+1 and B alone passes q∣n+3, each to valuation exactly one, and no word passes both.

If p and q are chosen comparable to b^(λk), then t=2λk+O_b(1) and both radices have log-size asymptotic to λ/(1+2λ) times log n. So this is a fixed-base, power-sized obstruction on a balanced exact histogram with one sharply specified positional moment. It does not contradict mixing on the full histogram or on polynomial-mass positional-moment subfibers.

## Actual finite twins and a conditional lift

Take b=6, k=4, h=2, and first-moment sum 3. Then A=217, B=42. With t=4 and S=197 the two starts are **281429** and **54629**. The pairs (281429,281431) and (54629,54631) are all prime by trial division; p=53 divides 281430 exactly once and q=6829 divides 54632 exactly once. Neither cross mark passes. Thus the two actual twin pairs have both digit counts and position sums identical, with the same suffix, and genuinely distinct first-power prime radices.

For any admissible fixed parameters above, adding the same prefix multiple b^(t+k)p²q² j leaves the hole and the exact valuations unchanged. The four affine forms are admissible: their coefficients vanish only at base primes or p,q, where the four constants are units (at additional base primes, if any, choose the starting base-six version; more generally impose unit conditions by CRT at those primes). Any other prime is at least five, and at most four roots cannot fill it. Dickson therefore gives arbitrarily large actual witnesses in the narrower fiber where that prefix is marked. This is conditional and identifies no nonzero limiting mass for the Hardy–Littlewood triangle.

## Every prescribed finite positional moment order

Fix d≥1 and demand every positional moment through degree d, as well as the histogram. Put H=2^d and E=H²/2. On the 2H consecutive sites m−H,...,m+H−1 place either Thue–Morse parity class, keep every site above it occupied, and every site below empty. Assume h,k−h≥E. Each parity class places H ones and gives equal moments through degree d: the generating-function difference is a translate of the product of (1−z^(2^i)), i=0,...,d, which vanishes to order d+1 at z=1. Their common first-moment deficit from the maximum is exactly E, since each class has half the total positional sum on that interval.

For **every** word in the resulting fiber, not just the two displayed words, total displacement E from the maximum forces all differences into the same 2E-site interval m−E,...,m+E−1. Indeed a partition of E has at most E positive parts and no part larger than E. Values of any two distinct words therefore differ by b^(m−E) times a nonzero integer of magnitude < b^(2E). For any distinct primes p,q>max(b^(2E),b^4), all words of this entire fiber are distinct mod each prime. Reuse the five-candidate suffix argument for the chosen two parity classes; one mark pins one class uniquely and the other pins the opposite class uniquely. No joint read exists, with both exact first powers, in a fixed base and at arbitrary large prime radices. The suffix length remains log_b(pq)+O_b(1). This complements the [positive mixing theorem on polynomial-mass positional-moment fibers](https://github.com/eliottcassidy2000/math/commit/b7b2e1aca116b4ad6fa8bea3653fb6e4172ae59a): these extremal fibers have bounded cardinality in k at each fixed d, rather than polynomial mass relative to the exponentially large balanced histogram.

Already at d=2 one can keep *actual* twin primes. In base six use eight upper sites and exactly four ones, position sum 14 and square sum 70. Enumerating the 70 four-subsets leaves exactly the parity classes {0,3,5,6} and {1,2,4,7}, values 54649 and 281274. With suffix 65 of length three, the starts are **11,804,249** and **60,755,249**, each followed two later by a prime. The first hits p=15739 in n+1 exactly once; the second hits q=15188813 in n+3 exactly once; no cross mark passes. Both radices are prime. A common prefix as above retains all the fixed moment readings as well as the hole, with infinitude conditional on Dickson. This is an exact finite example and a conditional lift, not the pooled prime estimate.
