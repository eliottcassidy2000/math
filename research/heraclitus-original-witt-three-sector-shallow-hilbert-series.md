# A three-sector Hilbert series at shallow cutoffs, at every Witt depth

This extends the [first-tail three-sector test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ee8024b46efd4ea8bc2de6dcb7ba3b17ab2881645d0/sources/riemann-original-witt-simultaneous-first-tail-three-sector.md)
in a different direction from the [thickened-diagonal count at e=2](https://github.com/eliottcassidy2000/math/blob/7d349d1f93ef26fdbb0e7cc2c4f9ba46b64cd522/research/littlewood-witt-three-sector-thickened-diagonal-count.md).
We allow all depths, arbitrary total weight, and different exponents
in the three sectors, while keeping each raw cutoff shallow: it must
be positive and no larger than its exponent. The result does not
extend to the order-75 certificate slice.

The source is [M01690:15–37](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-13/src/P/M01690.lean#L15-L37)
(w296434, w530030, w201001) and the [sector matrices of M34780](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-13/src/P/M34780.lean#L14-L37).
Use the [exact source valuation interpretation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/044fe39d1814ea6151dd117dcacbbbd2d04f08cb/sources/heraclitus-original-witt-local-jet-valuation-and-first-cancellation.md)
with raw value w=p^m nu at depth m+1. Work in characteristic p with
1<=e<p. Write X_j,Y_j for the original slot coordinates, and U_j,V_j
for a given sector's collapsing and noncollapsing coordinates.

## The exact shallow-cutoff ideal

For 0<p^m g<=e, the original test w530030(v,e,g) is exactly the ideal

    (U_0,...,U_(d-1)),     d=min(e,m+1).

For the inclusion, the t-orders of these coordinates are
p^j(e-j)>=e for j<d, by the source leading-term computation. For the
converse, reduce the scaled-probe substitution modulo t. The probe
vanishes, as do precisely those low collapsing coordinates. More
explicitly z_1 reduces to V(u) and

    V(u)^e z_2 = V^e( F^(e-1)(u^e) F^e(z_2) )

in characteristic p. Its successive coefficients at j>=e are
algebraically independent jointly with the noncollapsing V_j=z_(0,j).
Indeed their expressions are triangular in the independent
z_(2,j-e)^(p^e), with nonzero linear coefficient
u_0^(e p^(e-1) p^(j-e)) at index j. Lower-index terms involve only
earlier z_2 coordinates (after fixing u). Thus reduction has
exactly the stated coordinate ideal as kernel. Every polynomial
outside it has raw value zero. This proves equality for every
cutoff in (0,e], not just a lower bound on its generators.

With several such tests in a sector, keep only the smallest
positive-cutoff exponent there: its ideal is contained in all
the larger-exponent ideals. A nonpositive cutoff imposes no
condition and should be omitted.

## Joint count for three possibly different cutoff lengths

Let a,b,c be the resulting lengths d in the identity, swap, and
addition sectors. Put S=K[X_0,...,X_m,Y_0,...,Y_m]. Give X_j and
Y_j integral weight p^j. The simultaneous ideal is

    I = I_X intersect I_Y intersect I_C,
    I_X=(X_0,...,X_(a-1)), I_Y=(Y_0,...,Y_(b-1)),
    I_C=((X+_W Y)_0,...,(X+_W Y)_(c-1)).

In S/I_C, the first c coordinates of Y are the Witt negative
of those of X; all other coordinates are free. This is a
triangular homogeneous elimination because the coefficient of
Y_j in (X+_W Y)_j is one. The images J_X and J_Y of I_X,I_Y
are coordinate ideals in the remaining variables: the first
min(b,c) generators of J_Y are equivalent to the corresponding
X coordinates, by the triangular invertibility of Witt negation.
Thus their variable sets A and B share exactly the first
min(a,b,c) X coordinates.

For any set of variables E, write H_E(z)=product_(v in E)
(1-z^wt(v))^(-1). Let F be the variables of S/I_C outside
A union B. Then the exact intermediate Hilbert series is

    H_(S/(I_X I_Y + I_C))
      = H_F [ H_(A minus B) + H_(B minus A) - 1
              + sum_(v in A intersect B) z^wt(v) ].

Indeed a monomial not killed by J_X J_Y either avoids the
shared variables and uses at most one of the two exclusive
marked sets, or uses a single shared variable to the first
power and no other marked variable. All unmarked variables
are free. Since I_X and I_Y use disjoint original variables,
I_X intersect I_Y = I_X I_Y. The two-ideal exact sequence,
applied twice, now gives

    H_(S/I) = H_(S/I_X) + H_(S/I_Y) + H_(S/I_C)
              - H_(S/(I_X+I_Y)) - H_(S/(I_X I_Y+I_C)).

Each other term is simply a polynomial-ring series in the
surviving variables. Subtract from H_S to obtain the actual
common vanishing-space series in all total weights.

For equal lengths d, put
P=product_(j<d)(1-z^(p^j))^(-1) and
Q=product_(d<=j<=m)(1-z^(p^j))^(-1). The exact result simplifies to

    H_I(z) = Q² [ P² - 3P + 2 + sum_(j<d) z^(p^j) ].

At p=5, any m>=2, and equal e=3 with raw cutoff at most 3,
the first level-two direction X_0 Y_2 - Y_0 X_2 has weight 26
and passes all three tests; the formula counts it together
with the other weight-26 polynomials. At e=1 this specializes
to the single bottom polynomial X_0 Y_0 (X_0+Y_0), times the
unrestricted higher digits.

## An explicit generating dictionary in the equal-length case

In odd characteristic the Witt negative is coordinatewise
negative (each ghost exponent is odd; the identity descends
from the universal torsion-free polynomial ring). Hence
I_C=(X_j+Y_j : j<d). Besides the free higher digits, the
common ideal is generated by

    X_i Y_j - X_j Y_i,       X_i Y_j (X_k + Y_k),    i,j,k<d.

To see completeness, use X_i=a z_i, Y_i=b z_i. The kernel
of this Segre parametrization is generated by the displayed
2-by-2 minors: pairwise swaps transform any two allocations
of X and Y with the same z exponent vector and a,b degrees
into one another. In the image, for each fixed z exponent
vector, the coefficient is a homogeneous polynomial in a,b.
It must vanish on a=0, b=0, and a+b=0, so it is divisible by
ab(a+b). Conversely that factor ensures all three vanishings.
In the image ideal, ab(a+b) times a degree-three z monomial
is a lift of one displayed cubic. For a higher degree z
monomial extract a degree-three divisor and factor its
remaining homogeneous coefficient in the Segre ring.
This proves generation in the original coordinate ring.

All these counts use **total** Witt weight. They do not impose
separate original slot caps, which the third sector does not
preserve. This is a finite source-derived slice, not a new
Lean build or a reconstruction of a common absolute shtuka.
