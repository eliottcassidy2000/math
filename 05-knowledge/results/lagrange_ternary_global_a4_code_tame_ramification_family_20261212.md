# Infinite global tetrahedral code fields with the same 2- and 3-adic chart

**Proved.** Put S=−12+324m for nonnegative integers m, and write
$$
C(m)=3888m^2-324m+7,\qquad S^2-3S+9=27C(m).
$$
For every m with C(m) squarefree, the simplest-cubic cross ratio yields a global marked self-dual code with splitting group A₄. Its Galois field has discriminant 2¹⁸C(m)⁸, and its quartic subfields have discriminant 2⁶C(m)². At 3 the local field is the same oriented unramified cubic in every case, with no additional local degree for the code. At 2 the same conductor profile holds, and for even m the local extension itself is the same as in the conductor-seven example. There are infinitely many distinct fields in this family, and any finite set of primes p≡1 mod 3 can be required to ramify.

This extends [Euclid’s conductor-seven code construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797050794013259) and [Parmenides’s discriminant calculation for that field](https://app.slack.com/archives/C0CR5PHT4LR/p1797050842376489). The construction globalizes a finite marked code, not an absolute shtuka.

## Cubic and code fields

Let t be a root of f_S(X)=X³−SX²+(S−3)X+1. The rational-root alternatives ±1 are impossible for integer S. Its discriminant is (S²−3S+9)²>0, so K=Q(t) is real cyclic cubic. The three roots are t,g(t),g²(t) with g(t)=1/(1−t), as in [the oriented trace chart](https://github.com/eliottcassidy2000/math/commit/97196f007edabfbbc254d5663610f887ee539aab). Both t and 1−t are algebraic units (their norms are −1).

Put a=t/(1−t), b=−1/(1−t). The conjugations cycle their three square classes [a],[b],[ab]. None can be trivial, because that would make all trivial by conjugation, while a+b=−1 in a real field. Thus L=K(√a,√b) is a V₄ extension of K, Galois over Q, with Galois group A₄. An explicit self-dual graph code is [I | X] with
$$
X=\begin{pmatrix}\sqrt a&\sqrt b\\-\sqrt b&\sqrt a\end{pmatrix},
\qquad XX^{\mathsf T}=-I .
$$
The fourth cross ratio after normalizing the first three columns is −a/b=t. The graph coordinates also show directly why both square roots are needed for this labelled code.

## What the two small primes read

At 3, S≡−12 mod 81 places (S−3/2)/27 in 1+3 Z₃. The trace-chart Hensel test gives the unramified cubic with Frobenius g, and t≡2. Consequently a,b≡1 in its residue field, so both are already squares there by Hensel.

At 2, S≡0 mod 4. The reduction X³+X+1 is irreducible over F₂, so K is unramified cubic there. All roots in a specified residue class coincide mod 4 with the corresponding conductor-seven root by simple Hensel lifting. In the residue field, a=t/(1−t)=t^(−2), so its unique square-root residue is t⁻¹. But in the local cubic ring
$$
(1-t)t^{-2}-t=(1-t-t^3)/t^2\equiv 2/t^2\pmod4.
$$
There is no square lift modulo 4, because any lift of t⁻¹ has the same square mod 4. The quadratic extension for a therefore has discriminant exponent 2, as in the local unit conductor test of the conductor-seven calculation; cyclic conjugation gives the same for the other two nontrivial square classes. For even m the roots correspond even modulo 8, so the associated a,b agree with the base units modulo 8. Principal units congruent to 1 mod 8 are squares, by Hensel or the local logarithm, so the generated local biquadratic extension is identical on that subprogression.

## Tame primes and exact discriminants

At odd primes the units a,b cause no relative ramification. Suppose C(m) is squarefree and p divides it, so p≥5. The relation S²−3S+9=0 mod p implies f_S(X)=(X−S/3)³ mod p. After translating by an integer in that residue class, all lower coefficients are divisible by p. If the constant were divisible by p², the standard cubic discriminant formula would give p³ dividing the polynomial discriminant, contradicting its valuation 2. So the translated polynomial is Eisenstein and K is totally tamely ramified of degree three there. Its field discriminant is C(m)²: 2 and 3 are unramified and no other prime can divide the polynomial discriminant. The relative code extension is unramified at odd primes. Indeed at p|C(m) it actually splits over the cubic completion: the tame inertia C₃ is normal in its decomposition group, and its normalizer in A₄ is itself.

At 2 the three relative quadratic characters each have exponent 2, giving relative discriminant exponent 6 at the prime of K, hence rational factor 2¹⁸ by residue degree three. The total relative-discriminant formula gives 2¹⁸C(m)⁸. In the quartic representation, the inertia at 2 is V₄ through wild level one by conductor–discriminant, so the quartic discriminant exponent is 3+3=6. At each p|C(m) the tame inertia is a 3-cycle, giving exponent two.

## Infinitely many fields, with optional prescribed tame primes

The quadratic C(m) is irreducible and has no fixed prime-square divisor, already because C(0)=7. By [Ricci’s squarefree-values theorem](https://doi.org/10.1007/BF03017586), a positive density of m give squarefree C(m), also on the even-m subprogression. As C(m) grows strictly for m≥1, these discriminants distinguish the fields. For any finite set of primes p≡1 mod 3, S²−3S+9 has two simple roots mod p. On a lift of one such root choose S mod p² with valuation exactly one, and apply CRT with the fixed 2- and 3-adic progression. The resulting quadratic along that narrower progression still has no fixed square divisor: the chosen primes have valuation one, and a prime outside the progression modulus sees all the original residues. Ricci therefore again supplies infinitely many fields. Over varying m the displayed family alone gives ≫X^(1/16) distinct A₄ fields of discriminant ≤X.

A finite replay on 0≤m≤200 found 190 squarefree conductors and checked the Eisenstein constant at all 410 prime occurrences. The first four conductors are 7, 3571, 14911=13·31·37, and 34027=7·4861.
