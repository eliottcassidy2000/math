# A signed-digit complexity fence for the second Fermat orientation

Fix n≥2 and write J=2^(n−1), M=2^J, F_n=M²+1. The canonical sum of two squares is (M,1). A second primitive positive orientation would certify compositeness. Compare the [earlier Farey-edge certificate and axial fence](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/fermat_farey_edges_and_berggren_leg_fence_20261209.md): the new obstruction is global in angle. It prohibits sparse digit descriptions wherever they lie on the circle.

**Theorem.** If a,b>1 and a²+b²=F_n, their ordinary binary weights w_a,w_b satisfy w_a²+w_b²≥J+3. If they are written as any signed sums of powers of two with total term count s, put D=ceil(log₂(s²+3)). Then
```
J ≤ (s+1)(D+1)·8^(s/2).
```
In particular the total signed weight is at least (2/3)n−O(log n). This holds without a primitivity assumption. A fixed number of signed binary terms cannot contain a second orientation at arbitrarily high Fermat indices.

## 1. Ordinary digits

Expand the two squares as sums of K=w_a²+w_b² positive powers of two, retaining each ordered product separately. Exactly one summand is 1, since exactly one coordinate is odd. The remaining K−1 powers sum to 2^(2J). Merging equal powers in pairs to reach a single power exhibits a binary tree with K−1 leaves, so a smallest original exponent is at least 2J−(K−2). The odd coordinate is greater than one and less than 2^J, so it has a bit at some j with 1≤j≤J−1; its product with the unit bit supplies an exponent j. Thus K≥J+3.

## 2. Signed powers make a finite collection of linear chambers

Fix a choice of signs and partition of the s terms between a and b. Consider the three expanded expressions
```
a²+b²−2^(2J)−1,   a−1,   b−1.
```
Each is a signed sum of at most s²+2 powers of two. The exponents are nonnegative integral linear forms in the s digit positions and J, each with coefficient sum at most 2. A constant term has exponent zero.

In any one expression, sort the exponents and cut wherever the consecutive gap exceeds D. At a cut before exponent v the absolute sum of all terms below the cut is less than 2^v, since there are fewer than 2^D terms. Hence the expression vanishes iff each cluster vanishes: induct across the cuts using divisibility by 2^v. If the expression is nonzero, its sign is that of the highest cluster with nonzero subtotal, because that subtotal is a nonzero multiple of 2^u at its smallest exponent u and all lower terms have absolute sum less than 2^u.

For each of the three expressions record the sorted order, the **exact** consecutive differences inside each cluster, and the lower bound D+1 for every separating gap. This gives one rational polyhedron P in the nonnegative orthant, containing the named integer solution. Each cluster's subtotal divided by its smallest power is fixed throughout P on integer points. Thus every integer point of P still gives a²+b²=2^(2J)+1 with a,b>1. Keeping the two signs matters: retaining only the squared equation would admit the canonical family.

## 3. A long enough chamber would force an impossible polynomial family

At a vertex of P, choose s+1 independent active constraints. Their right-hand sides have absolute value at most D+1. A row is a coordinate constraint or a difference of nonnegative coefficient vectors of sum at most 2, hence has Euclidean norm at most √8. The denominator in Cramer's rule is a nonzero integer; expanding the numerator down the replaced column and applying Hadamard to the remaining rows gives J≤(s+1)(D+1)8^(s/2) at every vertex. Since P is pointed by nonnegativity, exceeding this bound forces a rational recession direction with positive J-coordinate. Clear denominators to obtain a nonnegative integer direction. Along the ray from the original solution, parameterized by t≥0 integral, the J-coordinate is r+mt where r=J is the original power of two and m>0.

Put X=2^t. The signed sums become integer polynomials A(X),B(X), since all exponents have nonnegative slopes and integer nonnegative intercepts. Equality at infinitely many X now gives
```
(A+iB)(A−iB) = (2^r X^m+i)(2^r X^m−i).
```
Both right-hand factors are irreducible over Q(i). Apply the [Vahlen–Capelli binomial criterion](https://www.numdam.org/article/CM_1990__74_1_15_0.pdf#page=15) to X^m−(±i2^(−r)). An odd prime divisor of m cannot be a power exponent for that constant: its Gaussian valuation at 1+i is −2r, a nonzero signed power of two. The constant is not a square either: r is even, 2^(−r) is a rational square, and ±i is not a square in Q(i). This also excludes the −4 times a fourth power exception, because −4 is already a square in Q(i). The case m=1 is immediate.

The two left-hand factors have the same degree, necessarily m. Unique factorization in Q(i)[X] therefore makes A+iB a constant multiple of one right-hand factor. At X=0, A(0),B(0) are integers with squared sum 1, so the multiplier is one of ±1,±i. This makes one coordinate identically ±1, contradicting a,b>1 at X=1. The asserted bound follows.

## Control, replay, and limitation

This is genuinely about the dyadic exponent, not merely its large size. For J=3k and x=2^k, the identity (x³−2x)²+(2x²−1)²=x⁶+1 gives a noncanonical orientation from four signed terms for every k≥1. The odd divisor of J is precisely what the binomial irreducibility argument cannot ignore. Evaluated this control for k=1 through 64 and checked the ordinary-weight inequality on those cases and on the archived F_5 and F_6 orientations. The F_5 orientation (62264,20449) has ordinary weights (9,9); F_6's (4046803256,1438793759) has (15,13).

The theorem constrains any proof using bounded digit trades; it does not force an additional orientation to exist. The unrestricted Fermat-prime question is open. This is an integer digit-geometry result, not a general factorization method.
