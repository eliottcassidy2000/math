# The complementary-pair certificate collapses at large ports: two tests, log-power 8

This sharpens the [factorization-free complementary-pair bank](https://github.com/eliottcassidy2000/math/commit/30ba7453bfa94636f3c3dc0bb1a3633e79563b54) for the hard progression p≡1 mod 840. It identifies the exact large-port class list for that *particular sufficient test*, gives a simple construction of the denominators on that list, and computes its large-bank asymptotic. It is not an asymptotic for actual failed rows or a proof of [Erdős #242](https://www.erdosproblems.com/242).

Let q≡3 mod 4 be a prime not dividing 840, write q−1=2r, N=(p+q)/4, F=gcd((q+1)/4,210), and let S_F denote the quotient set of divisors of F modulo q. The forced block F has all factors square modulo q by reciprocity. For q with r>4|S_F|, the complementary-pair computation certifies **exactly** the two lists

    p in −S_F   or   p in −4F S_F       (mod q).

For example r>4·81 is sufficient regardless of the forced block. For q>4·210³ the two lists have 2·3^ω(F) distinct classes in total.

## Parity uncouples the only universal terms

Use a primitive-root log chart modulo 2r. Write P=log(p), L=log(4F), R=P−L, and S=log(S_F) (an even, negation-symmetric set). The test ranges over odd a for the unseen nonsquare factor; put b=R−a, which is even. The allowable quotient logs are S+{0,±a}+{0,±b}. We need to hit r or r±P for every odd a.

Hitting the even target r−P also hits its inverse r+P, and requires omitting a. It occurs exactly when one of r−P, r−P−b, r−P+b belongs to S. The first term is independent of a. The odd target r requires using a and may assume the sign +a because negating r does not change it and S is symmetric. Its three tests are r−a, r−a−b=r−R, or r−a+b=r+R−2a in S. Again one is independent of a. If neither constant term belongs to S, each of the four remaining tests handles at most |S| odd values of a. For the coefficient 2, doubling is a bijection from the r odd classes onto the r even classes because r is odd. Thus they cannot cover all r candidates when r>4|S|. Translating the two constant terms back to residues proves the formula.

Both tests produce denominators without factoring any unseen part of N. If p is in −S_F, choose the known ratio g=−p in S_F. If p is in −4F S_F, choose s in S_F with p≡−4Fs and take the divisor ratio g=(N/F)/s, congruent to −1. In either case write g=A/B with A,B actual divisors of N: for the second case use A=(N/F)V, B=U when s=U/V from F. Then d₀=NA/B is a positive divisor of N². Set d=d₀ for g≡−p, or d=p·d₀ for g≡−1. It has d≡−pN mod q, so

    y=(pN+d)/q,  z=(pN+(pN)²/d)/q

give the required completion. Only the divisors of fixed squarefree F are needed.

## Exact large-bank decay

Over the rationals S_F consists of exponent vectors in {−1,0,1} on primes dividing F, so it has 3^ω(F) elements. Multiplying by 4F gives a disjoint list: at prime 2 the exponent moves by 3 if 2∣F and by 2 if not. Cross-products between the two rational lists and within each list are bounded in absolute difference by 4F³, since any candidate is either a/b or 4F·a/b with a,b divisors of F. Thus distinct points do not collide modulo q>4·210³.

For fixed Y, let beta(Y) be the relative prime density in p≡1 mod 840 missed by the complementary-pair residue bank at all q≤Y, q≡3 mod 4, q∤840. CRT gives the exact product over q of (1−c_q/(q−1)), where c_q is that test's certified-class count. Finitely many initial ports contribute a positive constant (each test considers only nonsquare inputs). For sufficiently large q, c_q=2·3^ω(F). Among q≡3 mod 4, the divisibility indicators for factors of F are independent on reduced residue classes modulo 840. Their frequencies are 1/2 for 2 (q≡7 mod 8) and 1/(ℓ−1) for ℓ=3,5,7 (q≡−1 mod ℓ). The mean of 3^ω(F) on this half of the reduced classes is

    (1+2/2)(1+2/2)(1+2/4)(1+2/6)=8.

The factor two in the class count cancels the one-half density of q≡3 mod 4. Mertens in the fixed progressions and the summable quadratic terms in log(1−c_q/(q−1)) therefore give

    beta(Y) ~ C/(log Y)^8,  C>0.

These are iterated limits: the relative prime density is taken for a fixed finite bank before Y tends to infinity. It is not a uniform growing-bank sieve or a lower bound on actual Erdős–Straus exceptions. It does give the exact asymptotic strength of this inexpensive certificate rather than just observing a high percentage for one cutoff.
