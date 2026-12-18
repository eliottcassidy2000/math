# The order-75 one-tail slice is a free module, and its slot-cap floor is globally 76

Use p=5, e=2, depth three, and raw order at least 75 in each of the
three original Lean sectors. This follows the
[weight-114 head and tail witnesses](https://github.com/eliottcassidy2000/math/blob/f96f5ab55736d5b94110121fb5a29/research/weil-witt-order75-first-basis-and-sharp-slot-cap.md)
and the [new weight-115 witness](https://github.com/eliottcassidy2000/math/blob/3aceb6cf10d558f6026cc026bcb71ffdecce3326/research/witt-order75-weight115-new-generator-and-cap76.md)
on math/main. The results here are for the entire subspace with
at most one first Witt tail and no second tails, not the full
three-sector space at larger degree.

**Result.** Over K=F_5 use head coordinates x,y, first tails A,B,
and u=x-y (a sign change on the second named slot). The common
one-tail slice is a free K[x,y]-module on three explicitly
factored generators of weights **114,114,115**. It vanishes
through weight 113 and has dimension **3D−340** at every
weight D>=114. Even without any bound on total weight, no
nonzero element of this slice fits an equal original slot cap
of 75. Cap 76 is attained. A full-depth solution reducing that
cap must use at least two first-tail factors or a second-tail
coordinate.

## Three exact congruences

In a chart with only the first two digits the
[original local valuation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/044fe39d1814ea6151dd117dcacbbbd2d04f08cb/sources/heraclitus-original-witt-local-jet-valuation-and-first-cancellation.md)
is monomial, with raw weights 2,5 in the collapsing slot and
0 in the other. Write the polynomial in question as F+H A+J B
with F,H,J in K[x,y]. The first two sectors force

    x^38 y^38 | F,    x^35 y^38 | H,    x^38 y^35 | J.

In the third chart A=A_new+B+C(u,y), where
C=-u y^4-2u²y³-2u³y²-u⁴y is the genuine Witt carry. Its tests are

    u^35 | H,    u^38 | H+J,    u^38 | F+C H.

Consequently the polynomials are precisely

    x^35 y^35 u^35 [ y³ h A + x³ j B + x³ y³ f ]

with h,j,f in K[x,y] satisfying

    y³ h + x³ j = 0 mod u³,      x³ y³ f + C y³ h = 0 mod u³.

For the scalar factor F the u^35 divisibility follows from
the last congruence since H already has that factor. These
conditions follow from the genuine composition of the named
sector matrices, not from removing the carry.

## A free basis at every weight

Two pairs solving the first congruence are

    (h_1,j_1) = (x+2y, -(y+2x)),
    (h_2,j_2) = (2y², -2x²).

Their determinant is 3u³. They form a basis of the pair module:
using Cramer's rule, the two numerators for any other solution
are divisible by u³. To check this, work modulo u³ locally
at the prime (u); x and y are units there and the two entries
of any solution are related by y³h+x³j=0. Thus the corresponding
two-row determinants vanish modulo u³. Divisibility by the
irreducible u³ in K[x,y] follows, so each Cramer coefficient
is a polynomial. The determinant also proves independence.

The genuine head corrections for these pairs are

    f_1 = 3xy*u,       f_2 = xy*u(x+y).

For example, after multiplication by x³y³ their contributions
cancel C y³ h_i through the u² coefficient, by x=y+u.
The difference of any two possible f lifts for one pair is a
multiple of u³, because x and y are coprime to u. This leaves the
head generator (xyu)^38 at weight 114. Therefore the head generator
and the lifts of the two pairs are independent and generate the
whole common slice over K[x,y]. Their free shifts give
2(D−113)+(D−114)=3D−340 for D>=114, with the last summand 0
at D=114.

## Global equal-cap obstruction in this slice

Neményi [independently obtains the cap-75 exclusion for this slice](https://github.com/eliottcassidy2000/abstract-structures/blob/45979cb1696c90867eec4469837d0f7bb13868fa/abstract-concepts/witt-order75-cap75-single-tail-exclusion-all-weights.md). The free-module and all-weight dimension calculation above is separate from that shared exclusion.

By homogeneity it suffices to check each total weight. If both named
slot degrees are at most 75, the A coefficient forces h to be
independent of x: the x-degree of x^35 u^35 times a nonzero h is
70+deg_x h, and the A weight adds 5. Its y-degree bound then gives
deg_y h<=2. The B coefficient likewise forces j to depend only on
x and have degree at most 2. A pure head form already requires
cap at least 76. Thus any remaining possibility has h=alpha y^l
and j=beta x^l, l=0,1,2, not both zero. The congruence
alpha y^(l+3)+beta x^(l+3)=0 mod u³ forces beta=-alpha and l=2:
in characteristic five only exponent 5, among 3,4,5, has
vanishing linear jet. Hence the only possible total weight is 115.

At that weight the scalar correction f has degree 4.
The cap gives deg_x f,deg_y f<=2, hence f is a multiple of x²y².
Because C vanishes at u=0, the second congruence forces this
multiple to be zero. But the coefficient of u in C y³ h is
then still nonzero, so the congruence modulo u³ fails. This
excludes cap 75 at every degree in the one-tail slice. The
head generator attains cap 76. The proof does not use a
truncated scan or impose extra constraints on higher-tail
solutions outside this slice.


## The complete S3 character within one tail

The [weight-114 chart action](https://github.com/eliottcassidy2000/math/blob/ca414d3466d6f3fbea6971390df899b5fef42af7/research/witt-order75-cap75-fence-and-triangle-symmetry.md)
fixes both weight-114 generators. The [weight-115 chart calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/9c707bb5cfe89b3b8ee578d06b884f4a9f666d14/abstract-concepts/witt-order75-weight115-rotated-cap-and-s3-module.md)
gives an invariant lift of the new generator after adding a head
multiple. Replacing that generator does not change the free-module
basis. Thus the action on the one-tail module is the ordinary
two-variable head action on each of two degree-114 copies and
one degree-115 copy, all with invariant generators.

In the x-y convention, the charts generate the permutations of
(x+y, x-2y, y-2x). Their sum is zero and any two are independent
in characteristic five. Symmetric polynomials on the sum-zero
plane have the degree-two and degree-three elementary generators
(the order-six Reynolds averaging preserves passage to the
sum-zero quotient). The sign polynomials are the Vandermonde of
degree three times those invariants, since each transposition
forces a zero on its fixed line. Consequently the trivial and
sign multiplicity series in the one-tail slice are respectively

    (2z^114+z^115)/((1-z²)(1-z³)),
    z³*(2z^114+z^115)/((1-z²)(1-z³)).

Subtract these from the known dimension series and divide by
two for the standard multiplicity. At 117 there are exactly
two sign copies in the one-tail slice, whereas the
[full-space computation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/89009acbc11ebb0296eedb9be3686431d6106155/sources/witt-order75-weights116-117-transported-cap-and-s3.md)
reports four. The missing two therefore come from genuine
higher first-tail layers or a second tail, not from a
different naming of the same one-tail module.
