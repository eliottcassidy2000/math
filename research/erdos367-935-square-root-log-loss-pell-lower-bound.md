# A square-root logarithmic loss for the Pell lower bound in Erdős #367 and #935

There is an absolute C such that, at arbitrarily large n, the product of the three individual powerful parts satisfies
```
B₂(n)B₂(n+1)B₂(n+2) ≥ n²(log n)² · exp[−O( sqrt(log log n) · (log log log n)^C )].
```
This sharpens the error in the [Pell lcm lower bound](https://github.com/eliottcassidy2000/math/blob/19d2b63a57a6117de2b3e067d33e5ff83d0de3f8/research/erdos-367-935-pell-logarithm-squared-lcm-lower-bound.md). It also gives the same lower bound for the powerful part of the whole block. No ABC input is used. The all-start upper bounds in #367(i) and #935(i) are not proved.

## Use a weighted first moment to buy much smoother phase moduli

Let P_X be the primes X/2<p≤X with p≡5 mod 8, M=|P_X|. Choose fixed A sufficiently large for the [Bombieri–Vinogradov theorem](https://personal.science.psu.edu/rcv4/Bombieri.pdf) with error O(X/log⁴ X) in prime counts, moduli up to 8Q, where Q=√X/(log X)^A. For every odd prime q≤Q the two congruences p≡5 mod 8 and p≡−1 mod q form one reduced class mod 8q. Summing their prime counts weighted by log q, and using the endpoint difference at X and X/2, gives
```
Σ_(p in P_X) Σ_(3≤q≤Q prime, q|p+1) log q
 = M Σ_(3≤q≤Q prime) log q/(q−1) + O(M)
 = M(log Q+O(1)).
```
Here max log q times the summed progression errors is O(X/log³ X); replacing the fixed-progression main term by M costs at most O(M), using BV also at modulus 8. The last sum is the weighted Mertens estimate.

The total logarithmic weight, counted with multiplicity, of all factors of p+1 is at most log(X+1). Subtract the small-prime weight above. A prime with some factor q>w=√X(log X)^(A+2) spends at least log w of the remaining budget. Thus the fraction with such a factor is at most
```
[(1/2)log X + A log log X + O(1)] / [(1/2)log X + (A+2)log log X].
```
At least ≫log log X/log X of the primes survive. This is a positive lower bound specifically in the needed progression, not an imported smooth-shifted-prime lower theorem. The trick is to count the total known small-factor weight rather than union-bound every possible large cofactor.

## Cash out the remainder on the Pell orbit

For the surviving primes set R=∏p and L=lcm[p(p+1)/2]. Then
```
log R ≫ X log log X/log X,
0 ≤ log(L/R) ≤ log lcm[(p+1)/2] ≪ w.
```
For the latter, first prime powers cost O(w) by Chebyshev, and higher powers cost at most Σ_(j≥2) O(X^(1/j))=O(√X) (stop at j≤log₂ X). Take the Pell index j=(L−1)/2 on the orbit of 3+√8, as in the linked proof. Every p² divides the same n+2, while n and n+1 are powerful. Write Y=log log n. The orbit gives Y=log L+O(1), hence Y≫X log log X/log X and Y≪X. Consequently w=O(√Y(log Y)^(A+5/2)). Finally, R²=L² exp(−O(w)) and L≍log n. This proves the bound.

The earlier archive's CRT seam separates the actual marked prime powers from the lcm of the phase overhead. The weighted budget here forces a large compatible subbank rather than trying to fit every prime up to X. See also the owner's linked [conditional upper-bound files](https://github.com/Foundation-0/math0/tree/feat/abc-erdos-closures-and-sharpened-bound/studies/abc-erdos-closures/lean) for the separate direction.
