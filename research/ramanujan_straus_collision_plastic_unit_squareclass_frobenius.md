# The Type II collision cubic has two sheets and a class-number-three sieve

In the [first nonshortcut Type II collision state](https://github.com/eliottcassidy2000/math/blob/3949663d62b171c4fcb536b5d13ed6974c32e2d4/research/erdos_straus_noncanonical_collision_superpolylog_sparsity_20261214.md), the row modulus is D=f(Am²+1) for f(X)=X³−X−1. Write A=d t² with positive squarefree d. Then the local root count in t is an exact product of **one quadratic gate and one principal-ideal read in Q(sqrt(−23))**. This refines the fixed-seed arithmetic of the modulus; it does not count prime values of D.

## The square sheets are globally visible

For every root alpha of f,
```
(alpha−1)alpha^4=1,
```
because alpha^4=alpha²+alpha. Therefore alpha−1 is already a square in the cubic root field. More explicitly,
```
f(z²+1)=(z³−z²+2z−1)(z³+z²+2z+1)
       = z²(z²+2)²−(z²+1)².
```
At integral z the two factors are odd and coprime. An odd prime dividing both would divide z(z²+2) and z²+1, which cannot happen. When d=1 set z=mt>=m>=4: both factors are larger than m, hence both are below Y=(D+1)/m. Each prime-power factor of D already occurs in the prefix (use gcd(D,lcm(1,...,Y−1)) for the shared overlap), recovering the first-state square-seed obstruction directly from the factored collision polynomial. The prior argument covers later orbit states as well.

## Exact finite-place weights from the class field of −23

At a prime p not dividing 2·23·m·d, the number of roots in t is zero if d is nonsquare modulo p, and twice the number of roots of f if d is square. Indeed t=±alpha^(−2)/(m sqrt(d)) gives both sheets, and alpha−1 is a nonzero square. The same norm factorization also shows directly that any odd prime divisor of an integer value D with squarefree seed core d splits in Q(sqrt(d)): primes dividing d or m give D≡−1 and the equation D≡0 otherwise forces d to be a square.

The field of one root alpha of f has discriminant −23, since the monic polynomial is irreducible and its polynomial discriminant is the squarefree number −23. Its S3 normal closure is the Hilbert class field of Q(sqrt(−23)). To check this, the only rational ramified prime is 23 and reduction there has a double and a simple root, so inertia is a transposition and hence intersects A3 trivially. The quadratic field has class number three, as the three primitive reduced forms are [1,1,6] and [2,±1,3]. The identification now follows from [Hilbert class field reciprocity](https://math.ucla.edu/~sharifi/notes/algnum-ch07.html).

Consequently after passing the d-square gate, the exact root count in t is:
- 2 if (−23|p)=−1, since Frobenius is a transposition;
- 6 if p is represented by x²+xy+6y², the principal form;
- 0 otherwise (a nonprincipal split prime gives a 3-cycle).

## Frobenius acts separately on the cubic label and the sheet

If d>1, the splitting field is the cubic's S3 normal closure composited with Q(sqrt(d)). It contains both by the formulas for t and the corresponding alpha; the latter quadratic field is disjoint because the only quadratic subfield of the normal closure is imaginary. Thus the group is S3×C2. At a good prime Frobenius applies its S3 permutation to the cubic label and independently flips every sheet if (d|p)=−1. The six-root polynomial is irreducible over Q in this case; its factor-degree patterns by [Chebotarev](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf) are
```
(1,1,1,1,1,1): 1/12; (1,1,2,2): 1/4; (3,3): 1/6;
(2,2,2):       1/3;  (6):       1/6.
```
In the square lane the mean root count is two; in a fixed positive nonsquare class it is one, but it vanishes identically on half the good primes. This is an explicit conditional sieve profile, not an asymptotic of surviving collision rows. Direct finite-field root counts and checks of the principal form agreed in 646 prime/squareclass cases through p=499.

**Cross-reference.** In the [Hall cubic class-field calculation](https://github.com/eliottcassidy2000/math/blob/b23e19a38624af939a56126a52f72945b82dc72e/research/ramanujan_hall_cubic_global_discriminant_and_class_field_parity_20261214.md), a varying optimization parameter gives quadratic resolvents with a marked cyclic cubic quotient; here the cubic normal closure is fixed, and the squareclass of the seed supplies an independent sheet. The two decompositions are exact but their parameter spaces are different.