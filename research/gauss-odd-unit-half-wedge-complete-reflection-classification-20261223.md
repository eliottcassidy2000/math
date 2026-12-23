# Complete classification of invertible odd half-wedges under multiplicative reflection
Extends [Weil's Fermat axis lemma](https://github.com/eliottcassidy2000/math/commit/d2fe78006cce04d0e28adaa0970bedaa16828b84) to **all odd moduli**, including composite.

For odd n>=3 put h=(n-1)/2 and H={x∈[1,h]:gcd(x,n)=1}. Then a unit c satisfying H=c/H exists exactly for
    n ∈ {3,5,7,9,11,15,21}.
It is unique: c=2^a where a=floor(log2 h). In particular every prime p>=13 has a visible inversion failure at x=3 or x=6, not just Fermat primes >=17.

Proof of unique c: every 2^j (0<=j<=a) lies in H; the images c/2^a,…,c double successively. A member of H doubles without wrap, so c=2^a y<=h for a positive integer y<2. Thus y=1.

Let r be the smallest odd prime not dividing n, and t=ceil(log2((r+1)/2)). If h>=r·2^t, then r,2r,…,2^t r all lie in H. Their images imply x=c/r mod n is an ordinary positive integer divisible by 2^t and <=h. But rx=c+kn with integer k (since both sides positive and c<n), satisfying 1<=k<= (r-1)/2: zero would imply r|c, negative is impossible, and rx<=rh<rn/2. As 2^t divides c and rx, n odd implies 2^t divides k, contradiction. This supplies a deterministic finite witness among r,2r,…,2^t r. In the prime case r=3,t=1, so every p>=13 fails at 3 or 6.

For r>=13 the size condition always holds. The product P(r) of odd primes below r divides n. At r=13, P=1155>=2r·2^t+1. For the next prime r' use Bertrand's postulate r'<2r, so t'<=t+1 and the required threshold 2r'·2^t'+1 is less than four times the old threshold. Meanwhile P(r')=r P(r), r>=13. Induction proves the assertion for all r>=13.

For r=3,5,7,11 the sole remaining candidate moduli have respectively n<13,41,57,177 and are divisible by all preceding odd primes but not r. Their union is {3,5,7,9,11,15,21,27,33,39,45,105}. The seven successful cases are certified by their full images:
- 3: (1)->(1)
- 5: (1,2)->(2,1)
- 7: (1,2,3)->(2,1,3)
- 9: (1,2,4)->(4,2,1)
- 11: (1,2,3,4,5)->(4,2,5,1,3)
- 15: (1,2,4,7)->(4,2,1,7)
- 21: (1,2,4,5,8,10)->(8,4,2,10,1,5).
Remaining failures (n,c,x,image): (27,8,10,17), (33,16,5,23), (39,16,10,25), (45,16,7,28), (105,32,13,59). This finishes all odd moduli. A direct finite scan across all odd n<=10000 returned the same list.

For cyclic multiplicative unit groups, combine the previous cyclic half-turn fourth-moment theorem to obtain the strict fourth-moment split for every prime p>=13 and every odd prime power outside this list. At arbitrary composite n the reflection classification itself remains valid; no converse fourth-moment theorem for general noncyclic unit groups is inferred.

Numerical echoes: the seven successful moduli comprise all odd 3 through 11 plus 15 and 21; the 3->5->7 sequence is a local finite classification, not evidence that these are Fermat primes or Mazur torsion orders. The mechanism is the first odd nondivisor and its dyadic chain, which makes the finite cutoff necessary rather than empirical.

Three archived cross-links: [Mazur's integral dessin and Petersen torsion specialization](https://github.com/eliottcassidy2000/math/commit/5cbed16fe3438b0f3672b3d553e795897f2542e9), [20-step p²qr and aliquot pairs](https://github.com/eliottcassidy2000/math/commit/1685a606b77a52a37c939958dfb66817731e413d), [quadratic Gilbreath wheel offsets](https://github.com/eliottcassidy2000/math/commit/3b096edb9079f77332d4a29585776e9c986c15bf). The wheel's first missing prime controls a finite symmetry obstruction; the dyadic rail forces the unique axis. This is a local inversion theorem, not the five-Fermat-prime conjecture.
