# Reflect the Fermat offset: a square-root sieve and one exact signed Collatz table pair

Let j>=3, M=2^m=S² with m=2^(j−1), F=M²+1, and write an alternative primitive representation with even first coordinate as

    a=M−h,     b²=1+2Mh−h²,     0<h<M,     a even.

The older three-neighbor argument reads h−1,h,h+1. There is another genuinely compatible chart: g=2M−h. It gives *the same* square b², since a is replaced by −a. The reflected chart strengthens the sieve even though it supplies no new orientation.

## Two physical wings give sieve dimension two

For either u=h or u=g, every odd prime divisor of u−1 must have (2/p)=1 and every odd prime divisor of u+1 must have (−2/p)=1. This is the pair of quadratic characters in the [older mod-eight table clock](https://github.com/eliottcassidy2000/math/blob/460f9edf3b5f6bc28a510af68401b680c936e510/05-knowledge/results/chanpak_collatz_norm_clock_20261115/TABLES.md); the second character is the product of the first with the sign character. Modulo p the two wings ban the applicable residues among 1,−1,2M−1,2M+1.

Outside 3 and 5, these give precisely 0,2,4,2 forbidden classes for p≡1,3,5,7 mod 8. The possible collisions require M≡±1 mod p, or p|M²−1. But M²−1 is the product of the earlier Fermat rungs, and every prime divisor of F_i for i>=2 is 1 mod 8: the order of 2 is 2^(i+1). Thus only 3 and 5 can collide in the classes that actually ban anything. At 3 the two banned classes coincide; at 5 the four reduce to three. All local systems have a nonempty complement. The mean number banned is two. The standard Selberg upper bound, with CRT remainders bounded by the product of the numbers of forbidden classes, gives O(H/(log H)²) survivors in every interval of length H>=3, uniformly in the rung; the residue locations vary but the local counts and dimension product do not. Compare the [upper-sieve framework](https://math.colgate.edu/~integers/n79/n79.pdf). This bound uses only the four neighbor tests.

## The whole residue table gives O(sqrt H) uniformly

For any odd p not dividing F, set f(h)=F−(h−M)² and t_p=1+(F/p), the number of roots of f mod p. The exact permitted residue count is

    nu(p)=(p−(−1/p)+t_p)/2=p/2+O(1).

Indeed the signed character sum of F−x² over F_p is −(−1/p): the equation y²=x²−F is equivalent to (x−y)(x+y)=F, with p−1 solutions. This sees the full square row, not just four entries. It also lifts explicitly. If A_p=(p−t_p−(−1/p))/2 is the number of nonzero square values counted by their h addresses, then modulo p^k the number of allowed h is

    A_p p^(k−1) + t_p [1 + (p−1)/2 * sum_(1<=s<=floor((k−1)/2)) p^(k−2s−1)].

Away from a zero of f all lifts of a square unit work. At each simple root, f maps that residue class bijectively to the multiples of p at depth k, by the invertible derivative. Count zero and the square values of positive even valuation in that class.

To apply [Gallagher's larger sieve](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/18/0/97714/a-larger-sieve), omit primes dividing F. This costs an absolutely bounded amount even as j varies: for each such p, ord_p(2)=2m, and p≡1 mod 8 for j>=3, so 2 is a square mod p and p−1 is divisible by 4m. Hence

    sum_(p|F) log(p)/p <= log(F)/(4m+1) = O(1).

Mertens' elementary weighted estimate gives sum_(3<=p<=Q,p not|F) log(p)/nu(p) = 2 log Q+O(1), uniformly. For a set of A allowed integer offsets in an interval of length H, counting colliding ordered distinct pairs modulo p and then prime divisors of their differences yields

    A [sum_p log(p)/nu(p) − log H] <= sum_p log(p) − log H.

when A>0, with the same prime bank. Choose Q=C sqrt(H) with one sufficiently large absolute C so the factor in parentheses is at least one; the numerator is O(Q). Thus actual square offsets in any interval have size **O(sqrt H)** uniformly in the Fermat rung. Equivalently the primes up to C sqrt(H), excluding the bad discriminant primes, already give this upper bound on survivors. This upper bound still makes no existence claim.

## An exact transfer to the signed multiplication tables

Because a is even, h is even. All prime factors of h−1 are 1 or 7 mod 8, so h−1 itself is 1 or 7 mod 8. An even h then must be 0 mod 8. The same holds for g. At prime 3 the square test bans h≡1; because M≡1 mod 3, exactly one of h,g is 0 mod 3 and the other is 2 mod 3. Consequently one wing u is 0 mod 24 and the other is 8 mod 24.

For the divisible-by-24 wing write u=6d. Its two neighbor **targets** u−1,u+1 have the same address d=(x−epsilon)/6, with epsilon=−1,+1 respectively. The corresponding **table moduli** are 8d−1 and 8d+1, genuinely 7 and 1 mod 8. The old table bridge is now literally

    (3(8d−1)−1)/4 = u−1,     (3(8d+1)+1)/4 = u+1.

Both have exactly two halvings (the targets are odd). On the other wing, the plus neighbor is divisible by 3 and has no unit-target address. The minus neighbor uses the positive CRT sign instead, despite its own residue 7 modulo 8. Thus mod-eight of the target must not be substituted for mod-eight of the table modulus: the prime-three sign must be carried separately, as in the [eight-state carry chart](https://github.com/eliottcassidy2000/math/blob/460f9edf3b5f6bc28a510af68401b680c936e510/05-knowledge/results/micro_macro_descent_atlas_20261205/OCTAL-CARRY-PRIME-THREE-COLLATZ.md). This is a definite map to two shallow Collatz arrows, not a claim that either arrow changes the Fermat rung.

Finally if e=v2(h), then e<m and v2(g)=e. Therefore v2((b−1)(b+1))=2e; since b is odd, the two valuations are exactly 1 and 2e−1 in one order. The two odd parts of h and g are coprime. Each of their prime powers goes to its own chosen factor b−1 or b+1, while the 2-primary sign chooses the factor carrying 2e−1. This is the integer lift information absent from the Bott-length residue chart.
