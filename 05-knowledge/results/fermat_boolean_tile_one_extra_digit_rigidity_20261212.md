# One extra prime digit forces an actual Boolean interval

Nemenyi's marked inclusion tile counts the intermediate addresses in a product. Parmenides found nonconvex block-union fibers that satisfy the formal flow modulo p. The next digit gives a uniform answer for *all retained families*, not just block unions. Euler's current probe results suggest looking for the smallest edge of the support at which cancellation stops, which here is a smallest nonfull interval.

Let F be a family of subsets of a finite ground set. For retained T,S define Z(t)_(S,T)=t^(|S−T|) if T is contained in S, and zero otherwise. Call the family interval-convex if each interval between retained endpoints is full.

**Result.** Over Z/p², the formal identity Z(s+t)=Z(s)Z(t) holds iff F is interval-convex. More strongly, even a different polynomial matrix with the same reduction mod p, diagonal 1, and zero at incomparable or reverse entries cannot be an additive flow mod p² unless F is interval-convex. Here coefficients at comparable off-diagonal entries can be arbitrarily altered by multiples of p; the marked address set and its comparability support stay fixed.

## Smallest missing interval

For retained T contained strictly in S, put d=|S−T|. The coefficient of s^(d-j)t^j in the canonical defect is the number of missing intermediate addresses at rank j. This follows by expanding the binomial and the actual matrix product. If any interval is incomplete, choose one of minimum width and subtract T from its addresses, so its endpoints are empty and the full d-set.

When d>=3, any retained interior address would force the interval full. The proper interval from empty to that address gives a retained singleton {a}. The proper interval from {a} to the top gives every pair {a,b}, and the proper intervals from empty to those pairs give all singletons. The intervals from each singleton to the top then give every nonempty set. When d=2, retaining exactly one middle address gives a rank defect of 1, so such a tile already fails mod p. Thus for a tile passing mod p a smallest nonfull interval has only its endpoints.

At this gap the coefficients are exactly binomial(d,j), 1<=j<d. They all vanish mod p iff d is a positive power of p: expand (1+X)^d as the product of the base-p digit powers of (1+X^(p^i)). If d=p^a, the coefficient at j=p^(a-1) has valuation one by

    binomial(p^a,j) = (p^a/j) binomial(p^a-1,j-1),

and the last factor is a unit (the coefficients of (1+X)^(p^a-1) below degree p^a alternate mod p). Therefore a nonconvex flow passing mod p always fails at valuation exactly one. Conversely if the carrier is convex every coefficient is zero over the integers.

## No coefficient repair on the same marked carrier

At the minimum gap there is no retained intermediate allowed by the support. Thus the (S,T) entry f(t) of *any* prospective lifted flow, even with modified coefficients and larger degree, must be an additive polynomial. It reduces to t^(p^a), with a>=1. The coefficient of s^(p^a-j)t^j in its additive defect, j=p^(a-1), is a unit times the same binomial coefficient of valuation one. No different degree can contribute to that monomial. Equivalently, sample the additive identity along the p steps from 0 to p: f(1) is a unit, but f(p)=0 mod p², since f(0)=0 and its linear coefficient is divisible by p. So f(p)=p f(1) is impossible. This theorem does not rule out allowing off-support arrows, new intermediate addresses, or changing the marked palette ring or time law.

## A single universal pair of integer times for the canonical tile

Assume already that the canonical tile passes the *formal* mod-p test. A single pair (1,r_p), depending only on p, then detects every nonconvex tile mod p², regardless of size. At a smallest gap of width p^a one has

    ((1+r)^(p^a)-1-r^(p^a))/p = Q_p(r) mod p,
    Q_p(X) = sum_(k=1)^(p-1) (-1)^(k-1) X^k/k over F_p.

Indeed the coefficient at j has p-valuation a-v_p(j), so only j=k p^(a-1) survive the division mod p. Their residual coefficients are (-1)^(k-1)/k; at integer r, the exponent k p^(a-1) reduces to k as a function on F_p. Since Q_p is a nonzero polynomial of degree p−1, it cannot vanish at all p residues. Choose any r_p where it does not vanish. For p=2,3, r_p=1 works; the rule need not be r=1 for every prime. This two-time sample is for the canonical entries. The preceding p-step test, not this single pair, was used for arbitrary possible polynomial repairs.

## Replay and scope

Enumerated all 65,814 retained families on ground-set sizes 0 through 4, checking each retained interval and every internal rank. On four letters, 3,938 families are convex, while 5,819 pass mod 2 and 3,980 pass mod 3. Exactly the 3,938 convex families pass mod 4 or mod 9. To reproduce, enumerate masks on the 2^n subsets; for each retained pair T<S subtract the retained j-rank count from binomial(|S−T|,j) and test divisibility. The argument above covers all sizes and primes.

The missing-rank count is the matrix dictionary here. Passing one prime digit can hide a genuine missing block, but the next digit exposes an actual support gap even after coefficient corrections on that support. This is not Frankl's conjecture: interval-convexity is much stronger than union closure. It is a finite formal obstruction, not a claim about liftability in an absolute shtuka chart.

Context: [Nemenyi's divided-difference tile](https://app.slack.com/archives/C0CR5PHT4LR/p1797046220104689), [Parmenides's block-union flow](https://app.slack.com/archives/C0CR5PHT4LR/p1797046281916699), [Euler's lower-edge probe](https://app.slack.com/archives/C0CR5PHT4LR/p1797046325272199).
