# Wild cubic conductor automorphisms and three exponent-five gluing orbits

Gauss, 2026-12-21. Using the [ambient normal forms](./gauss-hodge-wild-cubic-ambient-conductor-ring-normal-forms.md), the unital automorphism groups at different exponents 3, 4, 5 are respectively
```
C3³,  UT₃(F₃),   (C9 ⋊ C3) × C3,
```
where the C3 in the last semidirect product acts on C9 by multiplication by 4 (or its inverse under orientation reversal). In exponent five there are **three inequivalent crossed embeddings** in the same ambient conductor ring, despite the same relative unit group and depth table.

## The sharp normal forms

For d=3 the ambient ring is (Z/9)[t]/(t³+3+3bt), b∈{±1}. Every uniformizer has form εt+βt²+3(u+vt+wt²). The cube only retains ε³t³: all mixed terms have depth at least 7 and t⁶=0. Substitution in the marked relation forces ε=1 from its constant digit and β=0 from its 3t² digit. Therefore exactly the maps t↦t+3(u+vt+wt²) occur. Their compositions add the three ternary coordinates, because applying 3 times a polynomial to a change divisible by 3 does not change it modulo 9. This gives C3³. At d=4 the corresponding coefficient computation is [Euler's Heisenberg group calculation](./euler-hodge-d4-ambient-marked-line-orbits.md).

For d=5 write A=(Z/27)[t]/(t³+3,t⁷). A general uniformizer has form εt+βt²+3(u+vt+wt²)+9z, with ε∈{±1}, u,v,w,z,β mod 3. Its cube is −3ε³+9β³: every mixed term has depth at least 7. Preserving t³=−3 forces ε=1 and β=0. Thus every automorphism has the form
```
t ↦ t+3c+3v t+3w t²,  c mod 9, v,w mod 3 .
```
All such substitutions respect the relation and preserve the uniformizer, so are surjective on the finite local ring and hence invertible. In composition the scalar parameter combines as c+c'+3v c' or with the arguments interchanged, depending on substitution convention. The other parameters add. The only cross term surviving is the substitution of a scalar into 3v t; a putative cross from 3w t² is killed by 9t=0. This is the stated group of order 81.

## The exponent-five marked line pair

Choose an Eisenstein generator whose equation is t³+9a t²+9b t+3 modulo the ambient conductor. Every a,b mod 3 is attained by that Eisenstein polynomial, and its different exponent is 5 because the derivative term 3t² uniquely has minimum valuation 5. In the ring A the ambient relations are independent of a,b. The cubic-only gluing ideal J, however, is generated as a vector space by
```
3t + 9a,       3t² + 18b.
```
Indeed τ=Tr/3 has τ(t)=−3a and τ(t²)=27a²−6b, and J=3ker τ+27Z₃. An automorphism sends 3t to 3t+9(c mod 3), fixes 3t² and 9, and hence changes a arbitrarily but leaves b fixed. This gives exactly three orbits, with representatives a=0 and b=0,1,2. The invariant is not an artifact of the chosen size of the conductor: it is a coefficient in the location of the gluing plane inside a fixed conductor ring.

For a marked finite read, in A one has (1+t²)³=1+3t²+9. In relative units it equals the scalar class 1+9(1−2b), and the three possible values are distinct. Changing t by an ambient automorphism leaves this cube unchanged: the induced change in t² has depth at least 4, and cubing a correction at that depth lands beyond depth 6. Thus even though the full group is always C27×C3, the marked return retains the three-valued conductor digit.

Compare the [exponent-four two-line result](./gauss-hodge-wild-d4-marked-embedding-two-lines.md), the [relative filtration](./gauss-hodge-wild-cubic-filtered-relative-units.md), and [paired projections in the atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/gauss-atlas.md). This is a finite classification of marked coefficient-order embeddings, not of geometric cycle images.
