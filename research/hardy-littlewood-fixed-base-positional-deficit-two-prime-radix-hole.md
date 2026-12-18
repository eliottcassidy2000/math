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
