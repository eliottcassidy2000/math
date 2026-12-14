# One Lucas first hit can generate an exact marked divisor cube of later rows

The [two Lucas extensions of the fixed +1 prefix](https://github.com/eliottcassidy2000/math/blob/a3c903a515c447b238c140a4cad0dea025517db7/research/erdos_straus_lucas_square_successive_prefix_incompatibility_20261214.md) cannot reuse the entire prefix after an early hit. Nevertheless, fix **one** extension and its ordered primitive pair. By controlling only the factorization of its numerator quotient up to a finite cutoff, later rows along its marked modulus progression form an arbitrary chosen Boolean cube, with the original first row unchanged.

## Construction

Start with any [Lucas first hit](https://github.com/eliottcassidy2000/math/blob/b53f010165dab73c2013785c31adc3a114c2a668/research/ramanujan_erdos_straus_fresh_squares_lucas_and_mod3_obstruction_20261214.md): m=5, D=q², ac=Y=(q²+1)/5, a+c=q with q>5 prime, a,c positive coprime. Let L be the prefix lcm and M=lcm(5L,D). Choose the original reduced input-prime class p≡p0 mod M with a+cp0≡0 mod D. On it the integer S=(a+cp)/D progresses with step J=cM/D.

Crucially gcd(S,J)=1 throughout the class. Any prime dividing c cannot divide DS because it does not divide a. The prime q does not divide J since c is a unit at q, exactly one layer of q belongs to L, and M supplies the second layer already canceled by D. Every other prime dividing J either divides c or divides 5L, and in the second case DS≡a+c=q modulo that prime. Also 2 divides J from the prefix modulus 4.

Choose distinct large primes t_1,...,t_h, each 1 modulo 5ac and coprime to cM. Let T be their product. For any subset I, there are infinitely many primes p in the chosen first-hit class such that the **only divisors of S at most T** are the products of subsets of {t_i:i in I}. Impose S≡t_i mod t_i² for each chosen prime. For every other prime ell<=T, require S nonzero modulo ell. When ell|J this is automatic. Otherwise use the progression parameter p=p0+Mn: the S condition forbids one residue modulo ell, and the primality requirement p nonzero forbids at most one more. Such ell is odd, so a residue exists. At a chosen t_i the forced S residue implies cp≡−a≠0 mod t_i, so it causes no conflict. CRT on n gives a class of p whose residue is coprime to its modulus, and Dirichlet gives infinitely many arbitrarily large p. This is a finite CRT construction, not a statement of prime density across choices of I. More generally prescribing exact powers of the t_i gives products of chains instead of a Boolean cube.

For a multiplier t with 1<=t<=T, consider the marked progression D'=D t, Y'=(D t+1)/5. Keeping the same ordered primitive pair (a,c) requires 5ac|D t+1, equivalently t≡1 mod 5ac. The terminal equation is D t S'=a+cp, so equivalently t|S. Every selected subset product meets both tests. For sufficiently large p, S'=S/t≥a on all the marked rows, giving the required order of the two p-scaled denominators; taking p>DT ensures p does not divide the unscaled denominator. The explicit fraction formula is
```
5/p = 1/((Y'/c)S') + 1/(pY') + 1/(p (Y'/a) S').
```
The old prefix still rules out every row below Y. Meet and join of the selected multipliers are gcd and lcm. This preserves named Boolean coordinates like a marked tournament edit cube, unlike merely matching the number of configurations. **Exactness is for this pair and these modulus multiples**, not all pairs or all rows in the interval.

## Reproducible dimension-two witness

Take q=7, (a,c)=(5,2), t_1=101 and t_2=151. The prime p=2202684133890241 satisfies the row-10 prefix, and
```
S = (5+2p)/49 = 89905474852663 = 101*151*5895054413.
```
The last factor has no prime divisor at most 15251, by direct trial division. Therefore the exact marked row list through multiplier 15251 is **10, 990, 1480, 149460**. This uses 101 as an independent multiplier (it is not the base of a fresh cube in this family).

Primality certificate: p−1=2^6*3^2*5*7*11*13*17*19*29*81569, all displayed bases prime by trial division. The base 31 satisfies 31^(p−1)=1 mod p and gcd(31^((p−1)/r)−1,p)=1 for each distinct prime r in the factorization. This certifies p prime by the multiplicative-order test. All four reciprocal identities were checked by integer cross multiplication. This gives multiple exact later representations in one fixed Type II class, not an unrestricted solution of Erdős–Straus.

## The same construction starts at the cubic cutoff equality

The proof only needs that every prime common to S0 and J already divides m ac, and that the residue sieve is not asked to remove 2 unless 2 divides J. Indeed every admissible multiplier is 1 modulo m ac, so its prime factors never meet that compulsory support. In the [cubic cutoff equality family](https://github.com/eliottcassidy2000/math/blob/fc65926f56004ae806061fb8b5ac174cbc0ad394/research/erdos_straus_cubic_cutoff_equality_prime_square_plus_one_20261214.md), m=q+1 is even, D=q³ and the terminal sum is a+c=2q. The prime q does not divide J: the prefix contains only old layers of q, while the terminal modulus supplies all three. A prime dividing c cannot divide S0. For any other prime dividing J, the prefix makes D S0≡a+c=2q, so only 2 can be compulsory and it is already excluded by t≡1 mod m ac. Thus the same Boolean prescription works on every cubic equality terminal, including q=101 with (m,a,c)=(102,91,111). The distinct example above uses 101 as a multiplier, not a terminal base.