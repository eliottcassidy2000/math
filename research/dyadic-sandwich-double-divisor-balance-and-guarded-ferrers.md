# Double divisor balance on the dyadic sandwich: the marked exponent 21

The old [2,4,8 sandwich](../05-knowledge/results/simplex_tournament_mod18_20261205/TWIN-WHEEL-CONDUCTOR-TILING-PRODUCT.md) tests for prime-power flanks at centers 2^m. Here the test is the different [proper-divisor balance F=S+U](../05-knowledge/results/arithmetic_braids_20260917_divisors.md). A number >1 passes precisely in shapes p, p³, p²qr with three distinct primes in the last shape. This test is not a claim about twin-prime infinitude or the number of Fermat primes.

**Result.** For m≥2, the positive flanks 2^m−1 and 2^m+1 can both be balanced only at **m=2, m=21, or an odd prime m≥5**. The two exceptional exponents actually work. For the odd-prime class the exact remaining condition is: 2^m−1 is prime or of mixed shape p²qr, and (2^m+1)/3 has shape q²r with q,r distinct and neither 3. No existence claim is made for that remaining class.

The new actual example is
```
2^21−1 = 7²·127·337,
2^21+1 = 3²·43·5419.
```
All displayed factors are prime by trial division up to their square roots. At exponent 3 the old prime-power hit is 7,9, but 9=p² fails this balance. At exponent 1 the lower flank is 1, outside the definition used here. The complete even-index answer is therefore m=2, the actual center 4.

## The exponent staircase prunes the choices

By [Bang–Zsigmondy](https://durham-repository.worktribe.com/OutputFile/1495393#page=2), each d>1, d≠6 supplies a prime with exact doubling order d. For d|2m, it goes to the minus flank if d|m and to the plus flank otherwise. The primes at distinct orders are distinct. For m=2^a u with u odd, both flanks have at most three distinct prime factors, so
```
(a+1) τ(u) ≤ 4 + [6|m],
τ(u) ≤ 3 + [a=0 and 3|u].
```
These are counts of named order layers, not a claim that every factor is primitive.

If m is even, the inequalities allow only powers of two 2,4,8, or m=2ℓ with ℓ an odd prime. Exponents 4,8 fail on 15,255, respectively. At m=6 the minus flank is 63=3²·7, which has the wrong support size. For m=2ℓ, ℓ≥5, the minus flank consists of 3 times the coprime factors 2^ℓ−1 and (2^ℓ+1)/3; neither residual factor is divisible by 3. It needs three distinct primes by the order test. Thus each residual factor must be a prime power, and exactly one must be a square. Their residues mod 8 are 7 and 3, both impossible for a square.

If m is odd and 3∤m, then τ(m)≤3. The only nonprime case m>1 is m=ℓ² at an odd prime ℓ≥5. At that exponent
```
2^(ℓ²)+1 = 3 · ((2^ℓ+1)/3) · ((2^(ℓ²)+1)/(2^ℓ+1)).
```
The two non-3 factors are coprime: the gcd of x+1 and (x^ℓ+1)/(x+1) divides ℓ, for x=2^ℓ, but x+1≡3 mod ℓ. The 3-adic exponent is one. One of the two residual factors must thus be a square. The first is 3 mod 8. For the second, put x=2^ℓ and L=(ℓ−1)/2. Its square root is
```
x^L (1+x^(-1))^(-1/2) (1+x^(-ℓ))^(1/2).
```
Expand the first binomial factor through x^(−L). After multiplication by x^L, all terms except the last are integers: ℓ(L−j)≥2j for j<L. The last coefficient is nonintegral and has denominator dividing 4^L=x/2, so the truncated sum is at least 2/x from any integer. Since all binomial coefficients have magnitude at most 1, the total error is at most 1/(x−1)+1/(2x^(L+1))<2/x. Thus the second factor is not a square either.

If 3|m and m is odd, τ(m)≤4 allows 3,9,27 or m=3ℓ for a prime ℓ≠3. At m=3 the plus flank is 9; at m=9 the plus flank has 3³ and a coprime nontrivial factor (513=27·19); at m=27 it has valuation 4 at 3. None qualifies. At m=3ℓ, ℓ≠7, the minus flank is
```
7 · (2^ℓ−1) · ((2^(2ℓ)+2^ℓ+1)/7).
```
The three factors are pairwise coprime, by the gcd of the two elementary cyclotomic factors and LTE at 7. The two non-7 factors are both 7 mod 8; neither can be the required repeated square. The sole remaining m=3·7 gives the exhibited exact example.

Finally at an odd prime m≥5 the minus flank cannot be a nontrivial cube: if r³=2^m−1 then r³+1=(r+1)(r²−r+1), with the second factor odd and >1. The plus flank has 3-adic valuation one and a new prime of order 2m, so each balanced plus flank must have the stated two remaining factors with one repeated. In particular that repeated prime has exact order 2m and also satisfies 2^(q−1)≡1 mod q². This is a necessary arithmetic mark, not an exclusion of the residual prime family.

## Literal Ferrers–Zeckendorf coupling at 21

On either side keep exponent coordinates in the order (repeated prime, smaller singleton prime, larger singleton prime). The two factor boxes are exactly {0,1,2}×{0,1}×{0,1}. Using the [guarded Fibonacci coding](../05-knowledge/results/guarded_ternary_ferrers_decimal_metagraph_collatz_20261209.md), encode the repeated exponent by 00,01,10 and insert a zero guard after the pair and between the two singleton bits. The same marked address represents corresponding exponents on both flanks. Divisor order, side reversal, the three non-squarefree interior types, and the mixed-power floor board without weights are preserved exactly. This is an address in a Zeckendorf language, not the ordinary Zeckendorf expansion of each divisor value.

The weighted boundary still separates the two boards. The minus flank has six nonzero cube-zero residues, the plus flank two, since those masses are p−1 for repeated prime p. Both unweighted boundaries have rank one. The [weighted Smith board](./floor-zero-product-block-weighted-smith-and-proper-rank.md) likewise retains the actual totients, not just the exponent box. Thus 21 is a genuine later matched Ferrers shape even though it is *not* a later prime-power sandwich.
