# Order closure for the fixed-progression Smith denominators

Use the [fixed-progression repair criterion](https://github.com/eliottcassidy2000/math/blob/0c06a8f7bfa8dc42cf59c073011317193087dc22/research/erdos-smith-neutral-repair-in-fixed-prime-progressions.md): D=2^a M with M odd admits neutral repair exactly when a≤1 and 2^D≡−1 modulo M. Fix a in {0,1}. There is an exact prime-support classification, including arbitrary numbers of prime factors, without testing a power modulo the entire M.

## Prime-by-prime criterion

For each odd p let o_p be the order of 2 modulo p and u_p its odd part. Then M qualifies iff for every p|M,
```
v2(o_p)=a+1, and u_p|M.
```
Necessity is immediate modulo p. For sufficiency, modulo p^e the order is o_p times p^t with 0≤t≤e−1 (successively lift the cyclic residue class). Since p∤o_p and p^e|M, the odd part of the lifted order divides M, and its two-part is unchanged. Thus 2^(2^a M) has order exactly two modulo p^e and must equal −1, the unique element of order two. CRT finishes.

Consequently a proposed finite prime support S is possible exactly when every p has the required two-part and every prime factor of u_p also belongs to S. The least exponent of each q in that support is max(1,max_(p in S) v_q(u_p)); all independent increases are allowed. The condition is downward in the prime names because u_p|p−1. At fixed a, qualifying numbers are closed under gcd and lcm: the primes of the intersection have their dependencies in both numbers, and the primes of the union have them in at least one.

For a=0 the least prime of any nonempty support is 3. If there is a second prime, its odd order must be a positive power of 3: order 2 itself occurs only at 3. If 3 has exponent one in M, that new prime would divide 2^3+1=9, impossible. In particular the only odd squarefree denominator D≥2 in the original progressions is 3, and any successful odd D with more than one prime factor is divisible by 9. The first such case is M=9·19; here the order of 2 at 19 is 18. For a=1 the least prime is 5 and the first two-prime case is M=5·41 (order 20 at 41); thus D=410 gives the first squarefree example with two odd primes. The first-case claims also follow directly by minimizing the least-prime exponent: at the first available exponents the candidates divide 2^9+1=27·19 and 2^10+1=25·41; any smaller possible M at higher exponent would require a smaller second prime, but its order bounds rule that out (for a=0 no second prime below 19 has order 2·3^j, j≥1; for a=1 the only smaller candidate is 13 with order 12, whose odd part 3 is forbidden).

## Construct supports of arbitrary size

Suppose M qualifies and q is any prime dividing M. Put T=2^(2^a M). For each p|M, odd-prime exponent lifting gives
```
v_p(T^q+1)−v_p(T+1) = v_p(q).
```
But (T^q+1)/(T+1)>q. Hence the quotient has a prime P outside M: its entire part supported on the old primes is exactly q. Then M q P qualifies, since modulo the new prime 2^(2^a Mq)=−1 and raising to the odd power P preserves this, and the prime-by-prime criterion keeps every old local condition. Starting at 9·19 or 5·41, keep q fixed at 19 or 41 respectively. This constructs qualifying supports of arbitrarily large cardinality without increasing the exponent of the least prime (3² or 5 respectively).

Independent replay checked direct modular powering versus the order criterion on 59,998 pairs (a,M), all odd 3≤M<60000 in both branches: 21 odd-branch hits and 14 even-branch hits. This is a classification of the repair denominators in the comparison model, not arithmetic realization of consecutive starts.

Archive bridges: the [clock and cokernel](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/period-vs-cokernel) separation keeps prime-field order apart from precision; the [marked lattice](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-integral-lattice) motivates keeping each required exponent rather than a single squarefree shadow; the [block conversion](https://github.com/eliottcassidy2000/abstract-structures/blob/8739ac2bec5d8bf483d56575e5a56920de5cdd6a/abstract-concepts/erdos-367-935-exact-local-powerful-block-conversion.md) supplies the contrasting direct product of independent local conditions, whereas orders here couple a prime to smaller support primes.
