# Generalized Fermat: an exact exponent test in the unit sector

This is a finite, unconditional part of the [owner-linked generalized FLT problem](https://github.com/KStarGamer/prompts-for-problems-i-like/blob/2aea2780679007b2e8c006c459d6f8839903fb2d/generalised-flt.md). It does not classify all number fields satisfying FLT. Put x=X/Z and y=Y/Z in a putative solution. Here we first treat the sector where both ratios are units of the number field (or, more generally, S-units for a *fixed* finite set S of places).

## Exact classification of unit-supported exponents

Compute all pairs (a,b) of S-units in K with a+b=1. This is a finite and effectively computable set, by effective S-unit theory. For a concrete algorithm see [Alvarado–Koutsianas–Malmskog–Rasmussen–Vincent–West, §2 onward](https://arxiv.org/pdf/1903.00977#page=2): bounds on unit-group exponent vectors from linear forms in logarithms are reduced by lattices and then used in an exact sieve. Only the existence of an effective exhaustive procedure is needed here.

Write the S-unit group as μ_w × Z^r, using a generator ζ of μ_w and a fixed basis of the free part. Write
```
a = ζ^A ε^u,  b = ζ^B ε^v,
g = gcd of all entries of u and v, with g=0 if all entries vanish.
```
For an integer n≥3 the pair gives a Fermat solution x^n=a, y^n=b in S-units **if and only if**
```
n | g,     gcd(n,w) | A,     gcd(n,w) | B.
```
Indeed the free equations are coordinatewise divisibility and the torsion equations are n c=A mod w and n d=B mod w. The content g and the yes/no outcome do not depend on the free basis or on choices of root-of-unity coefficients: changing a free generator by torsion shifts A,B by multiples of n whenever the free divisibility succeeds.

For g>0 this is a finite divisor test. For g=0, a and b are roots of unity. Under any complex embedding, two unit-modulus numbers summing to 1 must be the inverse primitive sixth roots. Consequently:

- If K does not contain primitive sixth roots, the set of admissible unit-supported exponents is finite and computable. It is bounded by the maximum nonzero content among the unit-equation solutions (use zero when there are none).
- If K contains primitive sixth roots then **every prime p≥5** occurs. In the torsion sector precisely the n satisfying gcd(n,w) | w/6 occur. Non-torsion solutions add only the finite divisor sets above.
- This is also an exponent-complete decision for every fixed S. It is *not* uniform as S grows with the unknown prime support of x and y. For any ordinary Fermat solution some finite S exists, but an arbitrary bound on S would be an extra theorem.

## The quadratic unit sector is completely classified

Take S to be just the archimedean places. A rational unit is ±1, and no pair of such units sums to 1. In a quadratic field, if a,b=1−a are units then N(a),N(b) are ±1 and
```
Tr(a) = 1 + N(a) − N(b).
```
The four sign pairs give discriminants −3 or 5 for the resulting monic quadratic of a. Thus the only quadratic fields with any such unit-equation solutions are Q(sqrt(−3)) and Q(sqrt(5)). In the former, the inverse primitive sixth roots give the torsion solutions above. In the latter, let φ=(1+sqrt(5))/2. The trace and norm test lists a and b among φ, 1−φ=−φ^(-1), φ², φ^(-2), −φ, φ^(-1), and in every pair one entry has φ-exponent of absolute value 1. The generator φ is fundamental: a unit 1<u<φ would have integral trace strictly between 2 and √5 for norm +1, or strictly between 0 and 1 for norm −1. Dirichlet rank one then gives μ_2 × <φ>. Every pair has g=1, so **no quadratic field other than Q(sqrt(−3)) admits a nontrivial Fermat solution with both normalized ratios units, at any n≥3**. In particular this rules out the unit sector over Q(i), not the rest of its generalized FLT problem.

## All odd-prime collinear exponents are effectively decidable in a fixed field

On X+Y=Z we have y=1−x. For any odd prime p,
```
f_p(T) = [T^p+(1−T)^p−1]/p
```
has integral coefficients, is monic of degree p−1, and its coefficient of T is −1. The top degree cancels and the intermediate coefficients are divisible by p. Thus f_p(T)/T is monic with constant −1. Any nonzero root t and, by symmetry, 1−t are algebraic units as long as t≠1. There is no need to bound prime support here; it is automatically empty.

Apply the preceding *fixed* unit-equation computation to the powered pair. For each possible p from the content test, recover the finitely many p-th roots of a,b by the free and torsion equations and check x+y=1. If K contains primitive sixth roots the torsion solutions are explicit; otherwise the content bound is unconditional and finite. At p=3 the only roots are 0 and 1. At the independent exponent 4 the residual polynomial is T²−T+2, since T^4+(1−T)^4−1=2T(T−1)(T²−T+2); this collinear sector has nontrivial points exactly in fields containing Q(sqrt(−7)). This handles exponent 4 and odd primes on the line; it does not say a collinear point at composite exponent remains collinear when its coordinates are powered down.

In particular, for all odd prime exponents, the only quadratic collinear points with xyz≠0 are the primitive-sixth-root pairs in Q(sqrt(−3)) for p≥5. For a field with a real embedding the odd-prime collinear sector is empty even without unit computation: for real t, the power sum is less than 1 on 0<t<1 and greater than 1 outside [0,1].

## Relation to ongoing work

[Euler's quotient by the six-point symmetry](https://github.com/eliottcassidy2000/each-problem/commit/97487f944a43932450b6e03da13ffe777d3e6689) fixes p and asks for point degrees. The test here fixes K (or K,S) and determines exponents. The two directions retain different information. In the [operation-torus archive](https://github.com/eliottcassidy2000/math/commit/182a65029eadd6f17aa5e4e1dba213660fc5200e), return lengths detect torsion; here the simultaneous power-lifting invariant is the *free exponent content plus the torsion congruences*. Discarding either part can give false positives. Neither track resolves off-line, nonunit solutions or the Debarre–Klassen conjecture.
