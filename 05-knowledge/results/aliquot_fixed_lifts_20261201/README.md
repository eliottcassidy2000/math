# The ten-interior-divisor successors of 20 and the six-fixed-point cover obstruction

This follows [the 420 complement chart](../aliquot_isogeny_divisor_faces_20261201/README.md),
[the 19–20–21 bridge](../bridge_19_20_21_20261201/README.md), and
[the Fricke fiber ledger](../ten_odd_isogeny_levels_20261201/README.md).

## 1. Seven fixed points with at most twenty divisors

Write \(D(n)=\sigma(n)-2n\). The complete list of \(D(n)=2\)
with \(\tau(n)\le20\) is
\[
\begin{array}{c|r|r}
n&\text{factorization}&\tau(n)\\\hline
20&2^2\cdot5&6\\
104&2^3\cdot13&8\\
464&2^4\cdot29&10\\
650&2\cdot5^2\cdot13&12\\
1952&2^5\cdot61&12\\
130304&2^8\cdot509&18\\
522752&2^9\cdot1021&20
\end{array}
\]
Here \(\tau(n)-2\) counts proper nonunit divisors. Thus **650
and 1952 are exactly the fixed points with ten interior divisors**,
and **650 is the only \(p^2qr\) fixed point**, without a numerical
cutoff on \(n\).

### Proof by exponent type

Odd \(\tau\) means a square, whose odd divisor sum is incompatible
with \(2n+2\). Prime powers are deficient. The remaining exponent
shapes from factoring the even values of \(\tau\le20\) are
\[
(a,1)\ (1\le a\le9),\quad (1,1,1),\quad
(b,1,1)\ (b=2,3,4),\quad (3,2),(3,3),(5,2),(4,3),\quad
(2,2,1),(1,1,1,1).
\]
The primes in each shape are distinct.

* **Shape \((a,1)\).** Two odd primes give abundance ratio
  \(\sigma(n)/n<(3/2)(5/4)<2\). For \(n=2p^a\) with
  \(p\ge5\) the same bound applies. For \(n=2\cdot3^a\),
  \(D=(3^a-3)/2\ne2\). For \(n=2^a q\), the exact inverse
  is \(q=2^{a+1}-3\). The prime cases in this range are
  \(a=2,3,4,5,8,9\).
* **Squarefree triples and quadruples.** If even, the divisor
  sum and \(2n\) are divisible by four. If odd, even the
  four-prime ratio is at most
  \((4/3)(6/5)(8/7)(12/11)<2\), which also bounds the
  three-prime case.
* **Shape \((b,1,1)\), \(b=2,3,4\).** If all three primes
  are odd and the repeated prime is at least 5, the
  ratio is bounded above by \((5/4)(4/3)(8/7)<2\) at
  repeated prime 5, and by \((7/6)(4/3)(6/5)<2\) at
  repeated prime at least 7.
  With repeated prime 3, any other two primes except
  \(\{5,7\}\) give ratio \(<(3/2)(6/5)(12/11)<2\).
  The three exceptional inputs \(3^b\cdot5\cdot7\) give
  \(D=-6,30,138\) for \(b=2,3,4\).
  If the repeated prime is 2, parity modulo four rules
  out \(D=2\). Otherwise the even shape is \(2p^b r\):
  writing \(G=1+p+\cdots+p^b\), the inverse is
  \[
  r=\frac{3G-2}{4p^b-3G}.
  \]
  For \(p\ge11\) it is strictly between 3 and 5, using
  \(G/p^b<p/(p-1)\), so is not an odd prime. At \(p=3\)
  its denominator is negative. At \(p=5\) the ratios for
  \(b=2,3,4\) are \(13,466/32,2341/157\); at \(p=7\)
  they are \(169/25,1198/172,8401/1201\). This yields 650.
* **Shapes \((3,2),(3,3),(5,2),(4,3)\).** Two odd primes
  are deficient. If one prime is 2, the odd prime
  satisfies a monic equation. For \((3,2)\), the two
  equations are \(x^2-15x-13=0\) (discriminant 277) and
  \(x^3-7x^2-7x-5=0\). For \((3,3)\) there is only
  \(x^3-15x^2-15x-13=0\). For \((5,2)\) they are
  \(x^2-63x-61=0\) (discriminant 4213) and
  \(x^5-7x^4-7x^3-7x^2-7x-5=0\). For \((4,3)\)
  they are \(x^3-31x^2-31x-29=0\) and
  \(x^4-15x^3-15x^2-15x-13=0\).
  Both quadratic discriminants are nonsquares; each
  remaining equation has prime absolute constant and
  its only possible prime root fails by substitution.
* **Shape \((2,2,1)\).** When odd, rearranging to square
  the two least primes bounds the ratio above by
  \((13/9)(31/25)(12/11)<2\) unless the support is
  exactly \(\{3,5,7\}\). The three assignments of the
  single exponent on that support give \(D=-282,36,74\),
  respectively. The even shape \(2p^2q^2\) has odd
  divisor sum. At \(n=4p^2 r\) the inverse is
  \[
  r=\frac{7p^2+7p+5}{p^2-7p-7}.
  \]
  For \(p\le7\) it is negative; for \(p\ge37\) it is
  strictly between 7 and 9. For \(p=11,13,17,19,23,29,31\)
  the ratios are \(929/37,1279/71,2147/163,2665/221,
  3869/361,6095/631,6949/737\); none is integral.

The replay uses a divisor sieve as a cross-check through 525000,
not as the argument excluding larger numbers.

## 2. The 20 bridge splits at ten interior divisors

The two twelve-divisor fixed points preserve opposite halves
of \(19,20,21\):

* \(650=25\cdot26\) gives \(651=25^2+25+1\), the point
  count of \(\mathrm{PG}(2,25)\). The order 25 is itself one
  of the two genus-zero maxima in the odd rational cyclic-degree
  poset. Puncturing a point gives
  26 groups of 25 and 625 remaining lines. The lower neighbor
  \(649=11\cdot59\) is composite.
* \(1951\) is prime by trial division and \(1951\equiv3\bmod4\),
  so its Paley skew-conference border has order 1952.
  But \(43\cdot44<1952<44\cdot45\), so 1953 is not a
  projective-plane point count. In this pair of examples
  \(651=21\cdot31\) and \(1953=3\cdot651\); the factorizations
  do not identify the graphs.

For a prime \(r\nmid n\), the exact transport equation is
\(D(nr)=rD(n)+\sigma(n)\). A perfect kernel therefore gives
a **horizontal plateau** rather than a crossing. In the
four-prime chart, \(D(60)=48\), while \(D(84)=D(140)=56\)
because \(84=28\cdot3\), \(140=28\cdot5\). Along \(4qr\)
for fixed odd prime \(q\), the identity
\(D(4qr)=56-(q-7)(r-7)\) shows that \(q=7\) is the
only horizontal row. At 650 the deficient kernel is instead
50, and \(D(50r)=93-7r\) crosses level 2 exactly at \(r=13\).

## 3. Matching the Fricke set action still fails at the Petersen edges

Transposing labels 1 and 2 on the 20 ordered pairs of distinct
labels in \(\{1,2,3,4,5\}\) has six fixed points and seven pairs,
exactly the Fricke set profile. Forgetting order gives Petersen
vertices via \(KG(5,2)\). But a graph double cover requires
a perfect matching above each Petersen edge.

**Fixed-component rule.** For a connected simple base graph with
involution \(g\), a fiber-preserving involutive lift can swap or
fix each two-vertex fiber above a fixed base vertex. On adjacent
fixed vertices those bits must agree. Conversely agreement on each
component of the fixed-vertex subgraph is sufficient to choose
equivariant matchings in *some* double cover: use any matching
on a representative of each moved edge orbit and transport it;
on an edge fixed with both endpoints fixed the bits agree; on an
edge whose endpoints are exchanged one may match vertices to
their involution partners. Hence fixed-vertex counts of lifts,
as the cover varies, are exactly twice the subset sums of the
sizes of the fixed components. An assigned set lift forces a
matching defect at exactly the fixed-base edges across its
swap/fix cut, and all other edge matchings can be chosen invariant.
This does not prescribe a lift on an arbitrary already chosen cover.

For Petersen the base automorphism group is \(S_5\): the only
four-vertex independent sets of \(KG(5,2)\) are the five pair-stars,
and a vertex is recovered as the intersection of its two stars.
Any involution of the base is a label identity, transposition,
or double transposition. The first fixes the connected whole
graph. A transposition fixes exactly a four-vertex star, centered
at \(\{1,2\}\); a double transposition fixes two adjacent
vertices. Thus the only possible counts across all double covers
are **0, 4, 8, 20**, and each is realized by a trivial two-sheet
cover with the appropriate identical lift or deck swap. In
particular **six is impossible**, even if the double cover
is chosen freely. This also applies to any involution of the
[dodecahedral graph](https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/double-covers-of-graphs/4C6C74E71345E1C2C1048853BF638F4D),
because its antipodal fibers are intrinsic (the unique
distance-five partners).

The natural ordered-pair action flips the center of that fixed
star and fixes the three leaf fibers, so **exactly three
matchings must fail**. If one forgets the precise ordered-pair
action and prescribes only six fixed vertices, one could flip a
leaf instead; the sharp minimum defect is then **one**. This
separates a restriction of the natural model from the invariant
obstruction to an exact cover.

Run [the replay](replay.js) with Node to check the finite arithmetic
and the Petersen fixed-star claims.
