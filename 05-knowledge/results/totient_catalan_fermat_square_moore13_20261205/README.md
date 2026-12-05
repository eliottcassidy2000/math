# Catalan under halved totients, the 33→32 switch, and a Moore test at 13

## Two precise totient questions

There are no consecutive raw totients of two proper powers with positive bases ≥2: both totients are even. For a nontrivial Catalan analogue, ask that the *halved* totients be consecutive proper powers, with both inputs proper powers too. [Mihăilescu](https://doi.org/10.1515/crll.2004.048) forces the ordered output pair (8,9). The exact inverse fibers are
    φ^−1(16)={17,32,34,40,48,60},
    φ^−1(18)={19,27,38,54}.
The first comes from the binary Fermat weights; in the second, v₂=1 allows only one odd prime and the candidates p−1|18 are 3,7,19. Only 32 and 27 are proper powers in the respective fibers. Thus the unique lifted pair of inputs is (32,27)=(2⁵,3³). Their order reverses from 32>27 to 8<9.

## The balanced divisor shapes inside the Fermat cube

In the [divisor-balance model](../duck_primes_20260925.md), F=S+U selects exactly p, p³, p²qr (distinct primes in the mixed case); these have balanced rows (0,0,0),(2,1,1),(10,7,3). Intersect with φ(n)=2^a. Write F_i=2^(2^i)+1. The resulting objects are exactly:
- n=2 at a=0, or n=F_i prime at a=2^i;
- n=8 at a=2;
- n=4F_iF_j for distinct Fermat primes, at a=1+2^i+2^j.
No other cube or squared-prime axis survives, since an odd repeated prime divides the totient. Thus the mixed balance selects the two-element faces of the prime-selection cube, with a one-bit cost for 4. E.g. the first is 4·3·5=60 at a=4. In the 5,15,35 exponent lane, the first two are absent from this balanced family and 35 has just the prospective mixed object 4·5·F_5, forbidden since F_5 is composite.

For the entire inverse fiber let b_a tell whether a is a subset weight from the Fermat primes that exist. For b<a the choice of odd part is completed by one 2-power; b=a has two completions (odd, or doubled). Therefore A(a)=Σ_(b<a)b_b+2b_a and A(a)−A(a−1)=2b_a−b_(a−1). Five known weights 1,2,4,8,16 fill exactly 0,…,31. The next proposed weight 32 is absent because F_5=641·6700417: A(31)=33 and A(32)=32. A future first new Fermat prime would start with a jump of two, not one, since the missing old weight persists. The indefinite plateau after a=32 is equivalent to there being only five Fermat primes; it is not established.

## Literal square-sum four-cycle certificate

Fermat numbers cannot be proper powers. If an odd base is raised to an odd exponent bigger than one, its difference with 1 has an odd factor >1. For an even exponent, the two factors of the resulting square minus one differ by two and would both have to be powers of two, hence 2 and 4, which would give 9. Also every prime divisor of a Fermat number is 1 mod 4 (including F_0=3 as an exception to this last claim). For k≥1, if F_k is composite, it therefore has at least two distinct split Gaussian primes, and Gaussian unique factorization gives a second primitive positive representation up to order, besides 1²+m² with m=2^(2^(k−1)). Conversely such a second representation cannot occur for a prime.

Given F_k=1+m²=u²+v² with 1<u≤v<m and gcd(u,v)=1, set h=u²−1. In the ordinary square-sum graph the positive vertices
    1 → 3 → 1+4h → 4v²−1 → 1
give an undirected four-cycle, with consecutive edge sums 4, (2u)², (2m)², (2v)². Conversely a rectangle with these marked outer sums and normalized complementary square roots yields the second representation. A generic four-cycle is not the certificate; the anchor and sum constraints are needed. Scaling by four allows the edge with original sum 1 to use two distinct positive vertices.

At F_5, 1²+65536²=20449²+62264², giving the literal cycle 1–3–1672646401–15507222783–1. The second representation can be checked from 641=4²+25² and 6700417=409²+2556². Thus a specific square-sum configuration detects the missing weight responsible for 33→32. It is a compositeness certificate, not a proof that the next unknown term is composite.

## The two roles of 13 and the three of 33

For an odd leg t, let c=(t²+1)/2. The old [Moore parameter](../odd_leg_fifteen_chanpak_20261203/MOORE.md) is D(t)=(t²+3)/4=(c+1)/2. Thus t=5 gives (5,12,13) and degree 7. The spectral test for diameter two requires t|15 on the integral rail, keeping t=3,5,15; degree 2 is the separate irrational-discriminant case. The 3,5,15 are the nonunit divisors of 15. By contrast 5,15,35 are 5 times 1,3,7 (also successive fourth-dimensional simplex counts at sizes 2,3,4); they are odd-leg parameters, with D values 7,57,307. The extra 35 is excluded by the spectral test, even though its consecutive hypotenuse 613 is prime. And the prime hypotenuse 113 at t=15 does not exclude degree 57.

The earlier [three-corner classification](../odd_leg_fifteen_chanpak_20261203/MOORE.md) gives a genuinely different 13→33 connection: start H=13 in the (H,3H,7H,21H) chart, and three heights 13,91,273 are attained at odd legs 7,19,33, while 39 is missed. Thus 33 is the odd leg for D=273, not a permissible Moore discriminant. The 13 and 33 in the [partial Moore contact fixture](../moore57_quadratic_tensors_20261125/55-13-33-SYNCHRONIZED-REPAIRS.md) are just marked branch labels; the totient-fibre count 33 is yet another type.

There is nevertheless a global necessary modular test at prime 13 for the degree-57 graph. For a hypothetical A, let B=A+8I. The Moore equation gives B²−15B=J and BJ=65J. Over F_13, B²−2B=J and BJ=0, so B²(B−2I)=0. The integral spectrum gives algebraic multiplicities 1521 at 0 and 1729 at 2 after reduction. Since J has rank one and B−2I is invertible on the generalized 0 space, the nilpotent part has rank one: **one 2×2 Jordan block at 0**, all other blocks there of size one. Thus rank_F13(A+8I)=1730 and nullity 1520. This is a candidate rejection test, not a nonexistence theorem. At degree 7 the three eigenvalues 7,2,−3 are distinct mod 13, so there is no such collision despite 13 being that row's hypotenuse. [Hoffman–Singleton](https://doi.org/10.1142/9789812796936_0038)
