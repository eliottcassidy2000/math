# Why the extra parent pair is (1,11)

For positive integers put $a\star b=ab+a+b$. As $a\star b+1=(a+1)(b+1)$, the nonunit factorizations of 12 and 24 give all the parents.

| Output | Parents | Sum | Product | Shifted factors |
|---:|---|---:|---:|---|
| 11 | 1, 5 | 6 | 5 | 2, 6 |
| 11 | 2, 3 | 5 | 6 | 3, 4 |
| 23 | 1, 11 | 12 | 11 | 2, 12 |
| 23 | 2, 7 | 9 | 14 | 3, 8 |
| 23 | 3, 5 | 8 | 15 | 4, 6 |

The first output becomes a parent of the second since $1\star b=2b+1$. The unit is legitimate here even though the strict multiplicand graph excludes it.

**The two Fibonacci switches.** Use $a=F_k,b=F_{k+1}$ with $F_0=0,F_1=1$. The higher-sum pair with product one smaller must contain the extremes by [monotonicity at fixed sum](../catalan_moore_fibonacci_20261227/QUARTET.md#which-arrows-reverse). When its sum increases by one the pair is $(a-r,b+r+1)$ with $1\le r<a$ and $k\ge3$. The product drop
$$
 r(b-a)+r(r+1)-a
$$
increases strictly with $r$. At $r=1$ it is $2-F_{k-2}$, equal to one only at $k=3,4$. At $r=2$ when admissible it is $F_{k-3}+6$. This proves exhaustiveness in the proposed direction. At 23 the extra parent pair changes the gaps to four relative to $(3,5)$.

## A norm separates sums from products

Write $\omega=(1+\sqrt{-23})/2$. The principal norm is $Q(x,y)=x^2+xy+6y^2$. A reduced primitive positive form of discriminant $-23$ has leading coefficient $a\le\sqrt{23/3}$ from $|b|\le a\le c$, and $b$ odd. The boundary convention gives exactly
$$
 (1,1,6),\qquad(2,1,3),\qquad(2,-1,3).
$$
All three sums at 23 occur on the principal form,
$$
 12=Q(2,1),\qquad 9=Q(3,0),\qquad 8=Q(1,1).
$$
**None of the three products occurs on any of the three forms.** Respectively $11,14,15$ contain $11,7,5$ to odd exponent. The discriminant $-23$ is a nonsquare modulo each of these primes (residues $10,5,2$). For a form $ax^2+bxy+cy^2$ above, reduction of $(2ax+by)^2+23y^2$ shows that divisibility by one of these primes forces divisibility of both coordinates. The value loses two prime factors on division, proving the obstruction by descent. At 11 this separation fails, since the two lists of values are identical as sets.

The last two reduced forms represent 2 and the first does not. But the principal form represents $2^3$ primitively by $(1,1)$, whereas its representations of 4 have $y=0$ and are imprimitive. The norm bound $Q(x,y)\ge23y^2/4$ proves these smaller exclusions directly. Thus the first primitive positive power of 2 with positive exponent on the principal form is the Catalan 8.

## A second metric cycle and the three forms in one tournament

The factorization $23-1=2\cdot11$ gives two orbits of length eleven in the nonzero residues. More precisely $2^{11}\equiv1\bmod23$, so $H=\langle2\rangle$ has prime order 11 and is the square subgroup. The complement is $-H$. With the oriented [nearest step on the original torus](TORUS.md), the map
$$
 (2j,j)/11\longmapsto 2^j\bmod23
$$
identifies forward steps with doubling. The identity goes to 1. In the repository's [decorated Golay cycle](../shannon_golay89_cap_and_decorated_moore11_line_orbit_20261212.md), the step is five Frobenius powers, so the matching map is $j\mapsto y_{5j}$. These maps respect cycle adjacency with the indicated steps. Multiplicative order alone does not choose the step.

For $p=11,23$ let $R_p e_i=\sum_{s\in H_p} e_{i+s}$ where $H_p$ is the set of nonzero squares modulo $p$. The difference count is the same at every nonzero residue by square scaling and negation. Dividing the number of ordered distinct pairs by $p-1$ gives $(p-3)/4$. Thus on sum-zero vectors
$$
 R_p+R_p^\top=-I,\qquad R_p^\top R_p=(p+1)I/4,\qquad
 R_p^2+R_p+(p+1)I/4=0.
$$
At 23 set $R=R_{23}$ and take the two integer contrasts
$$
 v=e_1-e_0,\qquad w=e_0+e_1+e_2+e_3-e_4-e_7-e_{10}-e_{12}.
$$
Adding the indicated translates of $H$ shows that $Rw$ is even entrywise. Since $\|v\|^2=2$ and $\|w\|^2=8$, the three reduced forms have the concrete realizations
$$
 \frac{\|xv-yRv\|^2}2=x^2+xy+6y^2,\qquad
 \frac{\|xw\pm yRw/2\|^2}4=2x^2\mp xy+3y^2.
$$
The two signs reverse a basis orientation and give the same set of represented integers. At 11 the corresponding principal construction gives $x^2+xy+3y^2$. Thus the passage from the level-11 quadratic to the discriminant $-23$ uses the same square-difference count.

## Twin sandwiches and the binary plane

There are $4\cdot16=64$ affine maps on $\mathbb F_2^2$. The linear part has rank zero once, rank one $3\cdot3=9$ times by outer products, and rank two $3\cdot2=6$ times by choosing a basis. Translations do not change image size.

| Image size | Maps | Doubled center | Flanks |
|---:|---:|---:|---|
| 1 | 4 | 2 | 1, 3 |
| 2 | 36 | 4 | 3, 5 |
| 4 | 24 | 8 | 7, 9 |

Only the middle row gives twin primes. The last row has $2^3+1=3^2$ as its right flank, as in the [Catalan sandwich](../dyadic_twin_gate_catalan_moore_20261205/README.md) and [dyadic gate](../aliquot_dyadic_twin_sandwich_18_20261209/README.md). There is a structural obstruction to keeping the twin row. Modulo two, the Fibonacci polynomial $X^2-X-1$ and the level-11 polynomial $X^2+X+3$ both become $X^2+X+1$. It is irreducible. A linear part commuting with the Fibonacci map has invariant image, so has rank zero or two. **Every map in the twin row breaks this commutation.** In contrast $X^2+X+6$ at 23 splits modulo two, permitting a proper invariant line in the corresponding two-dimensional model.

## Two legs, the hypotenuse and constructibility

For a formal degree $d=n(n-1)+1$ and its odd gap $t=2n-1$,
$$
 t^2+(2d-2)^2=(2d-1)^2.
$$
This follows by subtracting consecutive squares. The legs $t$ and $2n(n-1)=4T_{n-1}$ are coprime because any common divisor also divides the hypotenuse, which exceeds the second leg by one. For $d=3,7,57$ the triples are $(3,4,5),(5,12,13),(15,112,113)$. The [excluded reflection](DIGITS.md) gives $(11,60,61)$. The triangle supplies integer lengths even for the reflection, so the multiplicity condition remains essential.

For an odd prime $p$ the regular $p$-gon requires the real coordinate $\cos(2\pi/p)$ of degree $(p-1)/2$. Indeed the cyclotomic polynomial is irreducible by Eisenstein after shifting by one and the nonreal root is quadratic over its real part. Straightedge and compass give towers of quadratic extensions, so $p-1$ must be a power of two. Its exponent must also be a power of two, since an odd divisor greater than one of the exponent would factor $p$. This is the Fermat-prime necessity. The 3- and 5-gons are constructible from $-1/2$ and $(\sqrt5-1)/4$, and subtracting $2\pi/3$ from $4\pi/5$ constructs the 15-gon. Thus all three surviving odd gaps give constructible polygons. The 11- and 23-gons fail, as does the 55-gon since every fifth vertex would construct an 11-gon. The combinatorial cycle on torus points needs none of these Euclidean constructions.
