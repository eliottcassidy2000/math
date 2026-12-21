# Projective point–plane gluing atlas: dyadic converse and odd-prime Pfaffian ranks

This extends [Euler's degree-57 point–plane transport and seven/four gluing result](https://github.com/eliottcassidy2000/math/blob/548421109838c940e76eef49ddc5fb979559c8b1/research/euler-moore-projective-dual-orthogonal-transport.md). The theorem works for all projective spaces PG(3,p), p an odd prime; only p=7 is the conditional Moore exterior. It counts integral overlattices and marked coordinate-change types, not graph completions.

## 1. The projective transport at every prime

Put n=(p+1)(p²+1). Let N_P,N_H be the line–point and line–plane incidence matrices and let I be point–plane incidence. Exactly as in Euler's argument,

    T=((p+1)I−J)/(p(p+1)),   N_P T=N_H,   TᵀT=I.

Indeed N_P I=p N_H+J and N_P J=(p+1)J; both incidence column Grams equal (p²+p)I+J because there are p²+p+1 lines through a point or in a plane and exactly one through two points or in two planes. Row and column sums of T equal one.

Let U and V=T U be the coordinate lattices and L=U∩V, locally at a prime. They are self-dual, so L*=U+V and their images in L*/L are complementary maximal isotropic subgroups for the bilinear discriminant form.

At p, the constant direction splits off since n≡1 mod p. On sum-zero labels the map is I/p. The image of I modulo p on sum-zero labels has dimension

    r=binom(p+2,3).

The incidence columns are evaluations of 1−ℓ^(p−1); homogeneous powers span all degree-(p−1) forms in four variables by the multinomial and grid interpolation argument (all coefficients nonzero modulo p). Their evaluation is injective; their sums vanish since p³ projective points are off a plane. Thus the discriminant space is hyperbolic F_p^(2r).

At a prime ℓ dividing p+1 to exact power ℓ^k, T=I/p−J/[p(p+1)]. The first term is integral; the only nonintegrality is the coordinate sum modulo ℓ^k. Thus L*/L=(Z/ℓ^k)^2 with the two coordinate axes representing U,V and perfect cross-pairing a unit divided by ℓ^k. For primes not dividing p(p+1) there is no defect.

## 2. All local gluings in one cyclic pair

Normalize the basis so the cross-pairing is 1/ℓ^k and self-pairings are integral. A maximal isotropic subgroup H corresponds to an integral unimodular overlattice. As its order is ℓ^k, its inverse image in Z² has index ℓ^k and unique column Hermite normal form

    (ℓ^i,0), (c,ℓ^(k-i)),   0<=i<=k, 0<=c<ℓ^i.

The cross-pairing of those basis vectors is integral, and the second self-pairing is integral iff ℓ^i divides 2c. For odd ℓ this forces c=0, yielding k+1 gluings.

For ℓ=2 there are k+1 rectangular gluings R_i (c=0) and k shifted gluings S_i (c=2^(i-1), i>=1). Thus exactly 2k+1 integral unimodular gluings. The even-overlattice condition sees the missing quadratic bit:

    q(a,b)=(a+b)/2+ab/2^k mod Z_2.

Both axes represent odd norm vectors, so this holds after normalizing the cross-pairing by an odd unit. For k=1 none of the three gluings is even. For k>=2 the even ones are exactly R_i for 1<=i<=k−1, and S_1,S_k: exactly k+1. Hence k odd gluings remain. For k=3 this is Euler's 7 integral /4 even census.

Exchanging the two marked charts sends R_i to R_(k−i), S_i to S_(k−i+1). There is exactly one exchange-fixed gluing: R_(k/2) if k even, S_((k+1)/2) if k odd. It is even exactly when k is even (when k=1 it is odd). This is a literal all-rung self-converse law, not an analogy with tournament class counts.

## 3. Hyperbolic p-sector: complete marked GL-orbit dictionary

Write the discriminant as X⊕X* with dim X=r and the symmetric cross pairing. For a Lagrangian W define

    a=dim(W∩X), b=dim(W∩X*), c=r−a−b.

The intersections A,B pair to zero. Choose A (Gaussian binomial [r a]_p choices), then B⊂A^⊥ ([r−a b]_p choices). In the residual hyperbolic quotient (A+B)^⊥/(A+B), W becomes a graph transverse to both shores. Such graphs are exactly graphs of invertible alternating matrices of order c. Hence c must be even, and conversely every allowed triple is realized.

The group GL(X) acting dually on X* is transitive on each such choice: it first maps the annihilating pair A,B to a standard flag and then normalizes the residual nondegenerate alternating form by its symplectic basis. Thus (a,b,c) is a complete orbit invariant under this marked group. The actual number of gluings of each type is

    [r a]_p [r−a b]_p I_c,
    I_(2m)=p^(m(m−1)) product_(j=1)^m (p^(2j−1)−1), I_0=1.

The last factor follows by dividing |GL_(2m)| by |Sp_(2m)| (or counting alternating bases). In particular the transverse-to-one-shore graphs are all alternating matrices, while those transverse to both are the invertible ones. The ratio for even r=2m is product_(j=1)^m (1−p^(-(2j−1))). At p=7, r=84, this ratio is approximately 0.854591988581.

Chart exchange is (a,b,c) -> (b,a,c). For r=2m the number of marked GL-orbits is (m+1)^2, the self-converse types number m+1, and exchange-merged types number (m+1)(m+2)/2. For r odd, r=2m+1, the corresponding counts are (m+1)(m+2), zero, and half the ordinary count. At p=7 the values are 1849=43², 43, and 946. These are comparison-lattice types, not isomorphism classes of graph orientations.

One may check the formula by summing over a,b: it equals the standard total of 2 product_(j=1)^(r−1) (p^j+1) maximal isotropic subspaces. An exact BigInt replay verified the equality for p=3,5,7 and r=1,...,10.

## 4. Two independent parity gates agree

Lucas parity of binom(p+2,3) gives r even iff p=3 mod4. Independently, the 2-primary defect exponent k=v_2(p+1) is at least two iff p=3 mod4. Therefore the following are equivalent in this exact projective comparison family:

1. p=3 mod4 (the Paley tournament sign regime).
2. A gluing exists transverse to both marked charts at p.
3. An even unimodular gluing exists at two.

In the full coordinate comparison over Z, the local choices at all defect primes are independent via the discriminant group's primary decomposition. So even integral unimodular overlattices exist iff p=3 mod4, also the necessary rank-divisibility condition n=0 mod8. The odd-prime transverse gate is stronger than a mere rank congruence: its proof requires a genuinely invertible alternating mixed comparison. No equality between these lattice gluings and graph completions has been assumed.

## Three archive transfers

- [March perfect-square determinant of I+2A](https://github.com/eliottcassidy2000/math/commit/92901c5f2c595fb3a4ee179df9895bb6a3ad3a7d): the new transverse condition uses exactly the same even-rank/Pfaffian mechanism, but on the residual comparison form, not on a tournament adjacency matrix.
- [Log-weighted Ferrers gluing](https://github.com/eliottcassidy2000/math/commit/1d0cdde1d2ab8c1f666808150888c82c9de19c9d): the two Hermite families encode a rectangular residual bank with or without one half-step seam; chart exchange keeps the actual shift rather than only the index.
- [The folded self-converse tournament matrix](https://github.com/eliottcassidy2000/math/blob/e6fcffbe61f15defc89357acdc36fc0f339f98f7/research/self-converse-tournament-folded-binary-matrix-and-ratio-max.md): the (a,b,c) classification is an explicit two-shore normalizer orbit problem, and the exchange-fixed diagonal is distinguished from pairs, as in the metagraph. It does not count A000568 itself.

## 5. The 43-by-43 type square and exact noisy read budget

For r=84 the admissible a,b have the same parity and sum at most 84. Write a=2i,b=2j for even types and a=2i+1,b=2j+1 for odd types. The maps

    even: (i,42−j)     (weak upper triangle)
    odd:  (42−j,i)     (strict lower triangle)

are a disjoint bijection onto the 43-by-43 square. Exchange is the anti-diagonal reflection (x,y)->(42−y,42−x), explaining the 43 fixed types directly. This is precisely a two-staircase square gluing with the reflexive seam retained once. It also makes the numerical [43-bit Pell feedback echo](https://github.com/eliottcassidy2000/numerology/blob/ed21bf902434a5b704f8fc579f2c80ff88c9e9c3/43/kaczynski-projective-gluing-self-converse-versus-pell-feedback.md) into a concrete new comparison problem.

If a query may read an arbitrary Boolean predicate of the marked type, identifying the type with one wrong answer takes exactly 15 fixed bits. The sphere bound excludes 14, since 1849*15>2^14. A binary Hamming [15,11,3] code has 2048 codewords, so assigning a distinct word to each of the 1849 square labels gives the matching upper bound. With one wrong answer and one marked erasure, exactly 16 fixed queries are necessary and sufficient: puncturing any erased coordinate gives the 15-bit lower bound, and the extended Hamming [16,11,4] code attains it. These are budgets for type identification with arbitrary predicates, not physical probes of individual lattice entries or a height estimate; the chart-local version is a separate question.

## 6. Actual swap-fixed gluings: the distribution on the 43 types

[Euler's actual swap-fixed gluing theorem](https://github.com/eliottcassidy2000/math/blob/da1a6e1179c81fa9f2bfd852e7625d9b1047bb6d/research/euler-projective-actual-exchange-fixed-gluings.md) selects a particular dot-product identification of the shores. A fixed gluing is the direct sum of maximal isotropic subspaces P,Q of the diagonal and antidiagonal split forms of dimension 84. In the common identification each has dimension m=42, and the orbit type is a=b=d=dim(P∩Q), c=84−2d.

For a fixed P, the exact number of Q of intersection dimension d is

    [m d]_p * p^((m−d)(m−d−1)/2).

Choose the intersection D⊂P, then in the split quotient D^⊥/D choose any maximal isotropic subspace transverse to P/D; graphs of unrestricted alternating matrices give the indicated power. Every such Q lifts uniquely. By the Gaussian-binomial product identity, the probability generating function for d, when Q is uniform, becomes

    E[z^d] = product_(i=0)^(m−1) (p^i+z)/(p^i+1).

Hence d has exactly the law of a sum of independent Bernoulli variables with probabilities 1/(1+p^i) for i=0,...,m−1. Half the probability is on each parity because the i=0 factor is fair. This holds at any split prime and dimension, independently of the chosen P. At p=7,m=42, the probabilities of d=0,1,2,3 are 0.4272959943, 0.4985119933, 0.0726996657, 0.0014880049; mean d≈0.6483927084. More than 92.58% of individual fixed gluings occupy just two of the 43 self-converse types. This is the lattice counterpart to the earlier marked Petersen partner-clock law: equal type support and uniform individual weighting are genuinely different, and the independent factors give the exact discrepancy. The full fixed count is [2 product_(i=1)^(m−1)(p^i+1)]², as Euler proved.
