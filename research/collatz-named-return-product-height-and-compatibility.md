# A named Collatz return has a product height cost, not separate local costs

The [automatic neutral centering theorem](https://github.com/eliottcassidy2000/math/blob/e88a44224ce6010cfd9f4484f8f4c22f59382e50/research/collatz-neutral-macro-return-forces-fixed-point-seed.md) charges the odd return wheel. Keeping the **same integer in its dyadic legality cylinder** multiplies the cost by the entire radix of the word. The combined condition is exact. Two named returns on one source also obey a determinant compatibility law, even when their individual odd receipts are allowed separately.

## General named word

For a prescribed nonempty signed shortcut word let its map be (A x+s C)/B, A=3^o, B=2^k, and set D=B−A (nonzero and odd). A genuine named trajectory returning to its initial residue modulo any positive integer M is exactly
```
D x = s C mod BM.
```
Necessity is immediate. Conversely reduction mod B is the unique dyadic starting class for the full word, and division by B supplies the return. To see uniqueness, the parity address bijects the k-bit words with the residues mod B; its actual class must make A x+s C integral upon division by B, and A is odd.

Let g=gcd(|D|,M). The return is possible iff g divides C, and then the positive starting heights form one class modulo L=BM/g, with
```
(D/g) x = s(C/g) mod L.
```
The factor D/g is a unit modulo L. Consequently the least positive seed is recovered exactly by this one invertible congruence, not by picking separate dyadic and odd representatives. If x is not a real fixed point of this word, then |D/g| x+|C/g|>=L.

For two or more specified words from the same seed, reduce each feasible congruence to its unit coefficient d_i, carry c_i and modulus L_i. Their conditions are jointly feasible iff
```
gcd(L_i,L_j) divides d_j c_i − d_i c_j     for every pair i,j.
```
This is generalized CRT after multiplying by the two units. If feasible, all starts form one class modulo lcm_i L_i. If the words represent prefixes of one orbit then the fixed dyadic addresses themselves impose prefix consistency. For general affine blocks the same determinant, up to the content factors and denominators, is the difference between the two composition orders. This gives the marked obstruction behind an apparently commuting local square.

## Exact neutral height and complementary pair

Use the three-choice macros in the linked theorem, with base neutral core x -> (243x+s601)/2048, and choose ell coprime to 95. Let Q=(2048^ell−243^ell)/1805. If the shallow return forces neutrality, write N=ell*H for the total number of neutral cores. Write d for the requested extra depth, so the wheel is Q^(d+1), and let
```
Lambda = Q^d / gcd(Q^d,H),
L = 2048^N * Lambda.
```
For that named duration the exact all-at-once condition is
```
1805 x − s601 = 0 mod L.
```
Indeed the full carry numerator is 601 G_N with G_N=(2048^N−243^N)/1805. The endpoint difference is G_N(1805 x−s601)/2048^N. The factor G_N is odd, so modulo the dyadic part one must impose the entire 2048^N. At each p|Q, the lifting identity gives v_p(G_N)=v_p(Q)+v_p(H), which leaves precisely Lambda on the odd side. Thus
```
x >= (2048^N * Q^d/gcd(Q^d,H) + s601)/1805.
```
The integer 1805 is prime to L, and 601 is a unit mod 1805. The two least seeds are (r_s L+s601)/1805, where r_s is the least positive solution to r_s L=-s601 mod 1805. Their sum is exactly L, and the sum of their ending heights is 243^N Lambda. In particular the exponential factor is not an optional extra precision condition: dropping it changes the smallest realizable marked integer.

For several neutral return durations H_i from the same source with the same Q and d, the exact common modulus on 1805x−s601 is
```
2048^(ell * max_i H_i) * lcm_i (Q^d/gcd(Q^d,H_i)).
```
The two factors serve different roles: the longest continuation pays the dyadic legality cost, while only the best shared valuation of the durations determines the odd precision. Serial returns at the same modulus yield nested total-duration returns, to which the same-source formula then applies.

For ell=2, Q=2291, H=1, d=1 the exact least seeds are 2880083325 (plus) and 6729067139 (minus), ending at 40546904 and 94734355 respectively. Their differences are 541 Q² and 1264 Q². The odd-only inequality from the neutral centering receipt is just of order Q/1805 in this example; the marked trajectory requires the product.

Archive bridges: [one-height Newton minors](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) suggest pricing all local conditions in the same integer; [CRT tournament traces](https://github.com/eliottcassidy2000/math/commit/b4eabcb81636b4a3ef35f1556ec076a2a61be1b1) distinguish separate modular reports from one jointly reconstructible integer; [Golay centroids](https://github.com/eliottcassidy2000/math/commit/c275ecc75826257b8c213ef6e4a1d746eff3e265) motivate keeping the marked fiber rather than only the return label. This is a theorem for named returns, not a proof that a fixed Collatz orbit must hit a prescribed return.
