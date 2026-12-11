# Three #699 rails share factors: a two-thirds exceptional exponent

For Erdős #699, adding the n-2 rail is substantially stronger if its repeated rational factors are not counted twice. For 3<=y<=X^(1/3), all 3<=i<=y and i<j<=n/2 have a common prime >y on every row n in [X,2X] outside a set with proportion
```
exp(-(2/3-o(1)) u log u),   u=log X/log y -> infinity,
```
in the same logarithmic range log y>=3 log u as the two-rail bound. For fixed y, only O_y(X^(1/3) polylog X) rows remain uncertified. For y=(log X)^A the saving exponent in the row count is (2/3)min(1,1/A). The case i=2 is handled for every row by a separate exact argument, not necessarily with a witness >y.

## Shared rational factors, with their integral marks

Let D_a be the >y part of n-a, with full prime powers, and m_a=(n-a)/D_a for a=0,1,2. For an escaping column j, absence of first-i common primes forces D_0|j and n mod p^e=a, j mod p^e in {0,...,a} for each prime power p^e in D_a. This is Kummer at the full prime-power digit. Write the reduced rational j/n=k/d, so d|m_0. For a>=1 a marked prime power at residue b in rail a satisfies
```
p^e | a k-b d.
```
This follows by reducing dj=kn modulo p^e. Since p>y>=a, we may reduce b/a to u/v, retaining the full divisibility p^e | v k-u d. Different rails have coprime D_a because differences between the offsets are <=y.

For a=1, the rational factors are k and d-k; for a=2, they are those same factors and d-2k. Thus for 0<k/d<1/2,
```
D_1 D_2 | k(d-k)(d-2k)
        <= (sqrt(3)/18) d³.
```
The constant is the maximum of x(1-x)(1-2x), attained at x=(3-sqrt(3))/6. Both copies of the endpoints were already the same factors; taking the product of two separately bounded rails incorrectly charges degree five instead of three. This is a necessary combined test, not equivalent to individual rail routing: D_1 cannot use the middle factor. For example n=15,y=5,j=7 passes both individual size tests but fails the combined size test. Direct arithmetic replay checked the implication in 635,904 cases through n=2500, including 7,466 individual escapes and 54,881 cases where the merged size test is strictly stronger.

At j=n/2, if D_1>1 its odd prime already gives a common carry (j mod p is the inverse of 2, larger than 1). Farther, for i=2: if n is odd or divisible by 4, every prime power dividing n can be used through its prime, which also divides binom(n,2), so a full escape would force n|j. If n=2 mod 4, the odd prime powers force (n/2)|j; then j=n/2 and any odd prime divisor of n-1 gives a witness as above.

## Three-way truncation for the exceptional rows

An uncertified row has m_0³ m_1 m_2 >= (18/sqrt(3))(n-1)(n-2), or m_1=n-1 at the central column. In either case m_0 m_1 m_2 >= X^(2/3) for large X. Stop a triple of smooth divisors d_a|m_a when its ordinary product first crosses Z=X^(2/3); the product is then at most yZ<=X. Apply the same positive divisor expansion as in the two-rail bound: on this event a sum over sub-divisors of the stopped triple has weight >= Z^beta. For each smooth triple with product <=X, the congruences n=a mod d_a are inconsistent or have a common modulus of at least (d_0 d_1 d_2)/2. Indeed the adjacent gcds are one, and gcd(d_0,d_2) divides 2. The expected truncated weight is thus at most an absolute constant times the cube of the normalized Euler factor product. Choosing beta=(log u-2log log u)/log y gives the new 2/3 bound. For fixed y there are polylogarithmically many stopped triples, and each class contributes O(X^(1/3)) rows. For logarithmic cutoffs use fixed beta<min(1,1/A) and take the limiting exponent.

## How far plain rational-factor merging can go

For any retained set A of positive offsets, away from exact fraction zeros, its marked product divides the product of nonzero linear factors over the union of reduced fractions b/a (a in A, 0<=b<=a). This gives a reusable Hall-like test for every subset of rails, not just singleton products. But its coarse exponent |A|/(number of distinct fractions) never exceeds 2/3: the two endpoints occur always, a=2 contributes one new primitive fraction, and each a>=3 contributes at least two primitive fractions not contributed by any other offset as *primitive denominators*. Equality is possible only for A={1,2}. Thus adding more rails to the *same crude size argument* cannot improve the new exponent. Improving it takes the actual prime-to-factor assignments, or information about the small smooth parts beyond their total product.

Archive prompts: the totient-weighted Farey sum (abe75417), reducible companion prime-to-factor allocation (8a3c12a5), and the Chan–Pak three-order overlap rail (8125c0ef). They suggested reducing fractions before charging the product and separating admissible routes from a mere pooled capacity.
