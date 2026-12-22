# Base-three antipodal grids: exact joint fibers, dimension spectrum, and the endpoint exception

2026-12-22. Extends [Euler's sharp base-three failure of pairwise compatibility](https://github.com/eliottcassidy2000/math/commit/c1d83568b2f667e4749524dfdf4b3c99951f3dfa) and [Shannon's base>=4 Fermat cube support packing](https://github.com/eliottcassidy2000/math/commit/48d4c52564f77357f9802ffb793ce79ac20d938a). Pairwise compatibility fails maximally at base 3, but the actual common-lift fibers still have an exact digit-cube structure with one special endpoint fiber.

Let K_3 be numbers with ternary digits 0 or 1 (translation treats any adjacent digits), and M=3^k+1. For a point x in K_3, its fiber is K_3 intersect (x+(1/M)Z) on the circle. Equivalently the common phase is Mx mod 1.

## 1. The exact fiber of an arbitrary infinite word

A residue lane r mod k of x is called flippable if its entire binary digit sequence in steps of k alternates 0,1,0,1,... or 1,0,1,0,... . Let s count those lanes. For x other than the two endpoints 0 and 1/2, its fiber is exactly all 2^s words obtained by complementing any subset of flippable lanes. The endpoints instead form one two-point fiber together.

Proof. Take two clean points x,y in one fiber and their digitwise signed difference d=y-x in [-1/2,1/2]. Signed ternary digits in {-1,0,1} have unique expansion except at boundaries of successive ternary intervals, i.e. points with some denominator 2*3^j. This follows by first-disagreement dominance, with equality only if every later digit is at the opposite maximal extreme. Since d has denominator dividing M, coprime to 3, the only ambiguous nonzero differences are +/-1/2; these can only join the two endpoints. For every other difference, multiplication by 3^k is negation modulo 1. Shifting its signed digits by k therefore gives the negated signed tape exactly (both real centered representatives lie strictly inside the half interval; uniqueness applies). Thus on a given lane its difference is identically zero or an alternating sequence of +1,-1. The latter forces both original binary lanes to alternate, with opposite first bits.

Conversely complementing an alternating lane r changes the point by
    +/- 3^(-r)/(1+3^(-k)) = +/- 3^(k-r)/M.
Such flips preserve the phase, and all choices are distinct. If one point is 0 and the other is not 1/2, no lane of 0 alternates, so there is no other lift. This proves the exact fiber statement, including the exceptional endpoints.

In particular every nonempty fiber size is a power of two. The all-flippable words are exactly the repeated block followed by its complement, and their phase Mx mod1 is 1/2: their values are (w+1/2)/M for the k-digit integers w with bits 0 or 1. The endpoint fiber is at phase zero. Thus for k>=2 there is exactly one size-2^k fiber, despite every pair of the M grid phases passing the balanced-ternary difference test.

## 2. Complete Hausdorff multiplicity spectrum

Put delta=log_3 2. For 0<=s<=k, the set of occupied phases having exactly 2^s lifts has Hausdorff dimension
    (1-s/k) delta.
For s=1 include the exceptional phase zero (a finite extra point). For a prescribed s alternating lanes their first bits are chosen once and all other digits on those lanes are fixed; the other k-s lanes are independent binary sequences. Requiring those other lanes not to alternate excludes only finitely many lower-dimensional choices and preserves the dimension (use independent Bernoulli bits on the free lanes). Finite union over the selected lanes gives equality. The map x->Mx mod1 is piecewise bi-Lipschitz and preserves the dimension of the source set. At s=k the statement reduces to one phase, except k=1 where both the all-flippable phase and endpoint phase have size two and dimension zero.

More generally for 1<=r<=2^k,
    dim_H{phase with >=r lifts}=(1-ceil(log_2 r)/k)delta.
No occupied phase exceeds 2^k lifts. When k>=2 and r>2^(k-1), only the all-flippable phase remains. This explains exactly how the pairwise/full-circle shadow overcounts joint compatibility while the actual digit-fold dimension survives.

## 3. CRT support packing still works for joint fibers, except endpoints

Every jointly liftable set other than the exceptional endpoint pair can be translated into a subset of the k-bit cube of integers w using weights 3^0,...,3^(k-1). This follows from the fiber formula: fixed nonflippable lanes are common and every flippable lane contributes a subset-sum bit. Thus the failure of the *pairwise inference* at base 3 is not failure of the *actual common cube*.

Suppose a polynomial phase modulo M has such a common lift. Its image for the independent primary inputs is a CRT product of their local image choices, by the finite prime-power periods of binomial-polynomial primary functions. A rectangle formed by independently changing two primary inputs satisfies a modular parallelogram identity on the four cube integers. Each coefficient of its difference polynomial lies in [-2,2]. Its total absolute value is <=3^k-1<M, so the modular identity is an integer identity. Moreover a nonzero leading coefficient of magnitude at least one dominates the lower digits since 2 sum_(i<j)3^i=3^j-1. Therefore the rectangle equation holds literally at every bit. Hence each bit is an additive Boolean function of the independent primary inputs. Its range prevents dependence on two varying coordinates: distinct active primary inputs must occupy disjoint digit supports, exactly as in the base>=4 support-packing theorem. The converse follows by adding disjoint bit subsets with the correct primary residues.

The special endpoint pair is outside that cube criterion. It can always carry f(j)=j/2 mod1, so the existence of a NONCONSTANT common-lift polynomial at modulus 3^k+1 says nothing about primality (the modulus is even). It is necessary to distinguish this actual endpoint branch rather than apply the Fermat rectangle criterion to base three.

## 4. Exact 2-primary obstruction in the cube branch

For even k, v_2(M)=1, and the only possible nonzero 2-primary difference is 1/2, which can occur only in the exceptional endpoint pair and never in a cube fiber. For odd k, v_2(M)=2; the additional possible differences +/-1/4 have the unique balanced ternary expansion +/-0.overline(1,-1), because (1/3)/(1+1/3)=1/4. Their k-digit support is every one of the k positions since k is odd, and they are anti-periodic at lag k. Thus any active 2-primary coordinate in the ordinary cube branch consumes the entire digit-support budget. No odd-primary coordinate can simultaneously vary. This is a sharp base-three analogue of the unit-norm obstruction, but derived by the full signed digit support rather than by pairwise compatibility.

The pure 2-primary endpoint branch enters at polynomial degree one. The ordinary 1/4 branch first enters at degree two: j odd indicator lifts modulo 4 as j-2 binom(j,2) (its higher differences vanish mod4); a nonconstant linear phase of denominator 4 would take all four values, whereas a compatible 2-primary fiber can use at most two (the two antipodal candidates cannot both coexist with a third). The base-three common-lift obstruction is thus an actual boundary between two 2-primary clocks.

## Fresh archival mechanisms

* [Ternary-Cantor Bessel–Cartier residual chamber](https://github.com/eliottcassidy2000/math/commit/0a19129982f42998dfb6f742a7db22308d2fd1de): first carry/borrow and the ternary digit restriction give a genuine exceptional chamber, rather than an unmarked scalar interval.
* [July Cantor witness-set equidistribution discussion](https://github.com/eliottcassidy2000/math/commit/3c8e0d41009c31b3b7427cee7835debb7d9e30d6): passing a modular diagnostic is not the same as covering the actual witness set; here pairwise full-circle tests are completely blind to the true phase sizes.
* [July complementary quarter-tiling fold](https://github.com/eliottcassidy2000/math/commit/d29af70278f7e36179da471a11776ca76d6bef38): once the natural involution is made explicit, the fiber multiplicities are given by independent named flip coordinates, not distances in a quotient that loses the pairing.

This is a ternary boundary theorem and does not solve the decimal pi digit question or a Fermat prime cutoff.
