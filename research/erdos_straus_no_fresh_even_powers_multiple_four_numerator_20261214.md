# Quadratic reciprocity excludes fresh square terminal rows when 4 divides the numerator

This closes the fresh-square case of the [full-prefix first-hit construction](https://github.com/eliottcassidy2000/math/blob/9fde635800083cf2605ba4ca4e250ef3cd898e94/research/erdos_straus_composite_first_type_ii_prefix_compatibility_20261214.md) for the Erdős–Straus numerator and all its multiples. The mechanism is a marked quadratic character, as suggested by the atlas's [divisor-symmetry card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/divisor-symmetry-unit-quotient/README.md).

**Theorem.** Suppose 4|m, D=mY−1=sR² with s positive and R odd, and s divides the shared prefix gcd g=gcd(D,lcm(mv−1:1<=v<Y)). No coprime positive a,c with ac|Y can obey a+c≡0 modulo g. This excludes every sufficiently large first-hit terminal in the fixed prefix class whose fresh prime power has even exponent. Combined with the existing large-row bound e<=2, the only remaining fresh power is a prime to exponent one. This is not a universal restriction on all prefix classes or an Erdős–Straus solution.

## The quadratic sign is forced on every divisor

Write s=d b² with d squarefree. Since D≡−1 (mod 4) and R odd, s≡d≡3 (mod 4). The primitive quadratic character chi(n)=(n/d) is the one of the fundamental discriminant -d. Each odd prime l dividing Y is coprime to d b R, since mY=1+d(bR)², and has (-d/l)=1. By quadratic reciprocity chi(l)=1. If 2 divides Y, then mY is divisible by 8, so d(bR)²≡−1 (mod 8), and d≡7 (mod 8). In that case chi(2)=1 too. Thus chi(a)=chi(c)=1 for **all** positive divisors a,c of Y, even without the primitive pair condition.

On the other hand, a+c≡0 (mod g) implies c≡−a (mod d). Then chi(c)=chi(-1)chi(a)=-1, since d≡3 (mod 4). Contradiction. For m=4 and s=3 this simply says that every prime dividing (3R²+1)/4 is 1 modulo 3, while the two factors chosen at the terminal must add to zero modulo 3.

## Apply it to the first-hit classification

For large successful rows the earlier proof gives a unique fresh q^e and D=sq^e with s<m and gcd(s,m)=1. The fixed cofactor s occurs in an earlier row once Y>s: choose 1<=t<m with st≡−1 (mod m), so (st+1)/m<=s. It follows that s|g. If e is even and q odd, apply the theorem with R=q^(e/2). The finitely many small-q or small-Y rows are unaffected by the asymptotic assertion; for q=2 the case cannot arise at 4|m because D is odd. The older e<=2 bound consequently leaves e=1. For each allowed cofactor s the earlier CRT construction still produces infinitely many compatible rows in a prime progression (and s=1 is the prime-row family).

The odd-numerator Lucas examples are not in conflict: in their square lane s=1 and the discriminant is even rather than a negative odd fundamental discriminant. The parity of the numerator is therefore structural, not an artifact of how the earlier prime-power proof estimated sizes.

As a finite check, exhausting all primitive pairs in 344 integral rows with m=4,8,...,40, 1<=s<m, D=sq² and q an odd prime at most 151 yielded 5,332 pairs and no compatible sum modulo s. The proof itself works for every odd R, not only primes.

## Even cofactor extension: eliminate the other square lane at numerator five

More generally let Delta be the negative fundamental discriminant of Q(sqrt(-s)). Whenever |Delta| divides s and every prime divisor of Y splits in this field, the same sign contradiction applies, since the terminal congruence forces c=-a modulo |Delta|. Odd primes dividing Y automatically split from the displayed norm identity; at 2 one needs either Y odd or the split quadratic character. In particular, writing s=d b² again, **every even b works regardless of m**: then 4|s, Y is odd, and |Delta| divides s, whether Delta=-d or -4d. This includes nonsquare s such as 8 or 12 as well as square cofactors.

For m=5 and q an odd prime other than 5, the fresh-square multiplier s<5 is either 1 or 4, determined by q² modulo 5. The s=4 lane is impossible since its square factor is even; equivalently every divisor of (4q²+1)/5 is 1 modulo 4. Thus any large successful m=5 fresh-square terminal must have D=q² with q ≡ ±2 modulo 5. The Lucas examples witness this surviving cofactor, not the eliminated s=4 lane.

## Explicit cutoff, and no fresh cubes or higher powers at q>m

The same shared cofactor improves the exponent estimate without a Pell calculation. Assume D=sq^e is the unique-fresh-power decomposition and Y>s. Let j be the least positive integer with s q^j>m, and put Q=q^j. If e>=3j, then q^(e-j) lies in the prefix: its least multiplier in the residue -1 modulo m is the least positive residue of sQ, which is <sQ. Also s lies in the prefix as above. The fresh prime q cannot divide s (D uses its full q-adic exponent). Thus s q^(e-j) divides A+B for the compatible pair, where A=max(a,c), B=min(a,c); in particular A>=s q^(e-j)/2.

Write u=Y/A, so B divides u. Then m u=(s q^e+1)/A<=2Q+2/(s q^(e-j)). Since the fractional term is strictly less than 1 and m u is integral, m u<=2Q. From m u A=sq^e+1 and A+B≡0 modulo q^(e-j) one gets q^(e-j) | m u B+1. But for m>=5 this positive integer is at most 4Q²/m+1 <Q² when Q>=3, and Q=2 is already impossible since m u<=4. For m=4, Q is odd, so m u<=2Q-2 and m u B+1< Q² too. This contradicts q^(e-j)>=Q². Hence e<3j.

In particular q>m gives j=1 and **e<=2** directly, for every m>=4. If q<=m, minimality of j gives Q<=m q/s, and e<3j gives D<=s Q³/q<=m³ q²/s²<=m^5. Thus for D>m^5 (where the unique-fresh-power decomposition and Y>s hold) the prime q is necessarily >m, and only e=1 or e=2 may occur. For 4|m this gives the explicit cutoff D>m^5 for the prime-only conclusion. The cutoff need not be sharp; the separate exact numerator-four classification has no cutoff.
