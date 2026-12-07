# The arithmetic square, harmonic ghost, and two kinds of fourth coordinate

The repo's [four-vertex boundary atlas](../micro_macro_descent_atlas_20261205/FOUR-VERTEX-BOUNDARY-QUATERNION-ATLAS.md) already resolved individual projective approaches, and the [fruit tetrahedron](../fruit_tetrahedron_smith_20261206/TETRAHEDRON.md) used a signed fourth conductance to close a visible three-edge chain. Here we connect them to [the primitive tournament triangle](PRIMITIVE-TRIANGLE.md) and [the Pythagorean ghost](GHOST-345.md).

## 1. One projective box for four operations

For x=X/Y and y=Z/W use the homogeneous coordinates (A,B,C,D)=(XZ,XW,YZ,YW) in P³. They form the rank-one Segre quadric AD=BC. The four sphere-valued readings are
    x+y=[B+C:D],   x−y=[B−C:D],   xy=[A:D],   x/y=[B:C].
The notation [0:0] is not a point of P¹. This is why multiplication has unresolved mixed corners (0,∞),(∞,0), division has (0,0),(∞,∞), and both addition and subtraction have (∞,∞). In particular infinity plus infinity really is indeterminate on the complex sphere; x=1/t, y=−1/t+L gives any finite sum L, while x=y=1/t gives infinity.

**Common resolution.** Six ordinary point blow-ups suffice, and are necessary among sequences of point blow-ups. First blow up all four corners. At (0,0), division now reads the first approach slope [x:y]; at (0,∞) multiplication reads [x:1/y], with the reciprocal chart at (∞,0). At (∞,∞) put c=1/x, b=1/y and write b=kc. The quotient is k, but the sum and difference are (k+1)/(kc), (k−1)/(kc). Only the cancellation directions k=−1 and k=+1, respectively, still fail to give a value. Blow up these two distinct points of the first exceptional line. There the vanishing numerator and c are local coordinates, and the denominator is a unit times c, so one blow-up at each resolves the readings. The complementary first chart gives no additional base point. Necessity follows because all four corners are genuine base points and each of the two residual directions still supports different outputs. This uses the standard local [blow-up charts](https://stacks.math.columbia.edu/tag/01OF) over characteristic zero.

There is no contradiction with sum on the diagonal being 2x: restricting to a specified approach can resolve an operation that cannot be evaluated on two independently varying inputs.

## 2. The tetrahedron behind the rational 3-cycle

Apply the old marked-bracket construction to four projective sites
    (∞, 0, −1, t),
with homogeneous columns (1,0),(0,1),(−1,1),(t,1). For the three opposite-edge matching products A'=b01 b23, B'=b02 b13 and C'=b03 b12, one obtains
    (C',−B',A')=(1,t,−1−t).
This is exactly the projectivized dynamical code (a,b,d), with t=b/a; choosing a primitive integer representative recovers the previous arithmetic model. The tetrahedron therefore supplies the three edges' data without merely drawing a fourth vertex next to a triangle. Its fourth site is a cross-ratio coordinate; the Plücker relation A'−B'+C'=0 enforces closure.

The three omitted parameters t=0,−1,∞ are collision points of the tetrahedral chart. At t=0 the transport readings are u=t, v=−(1+t)/t, w=−1/(1+t). Their separate limits are 0,∞,−1. Substitution into uvw is meaningless, but their common rational germ satisfies uv=−(1+t) and uvw=1. The correlated approach retained the information that the separate limits erased. This is a literal 0·∞ instance in the earlier tournament transport.

The Euclid ghost t=1 is not one of those collisions. It is the harmonic quadruple (∞,0,−1,1), and the code (1,1,−2) is fixed under swapping its two positive entries. In the projective coordinate this is t↦1/t; its other fixed point −1 is already a puncture. Thus t=1 is the only nonsingular fixed point of this involution. It selects the rational base c=−29/16 while sending the Pythagorean difference leg to zero. A collision and a symmetry-fixed ghost are different geometric events.

## 3. An exact reading of {f,+,−,g} on the same quadric

The requested four slots can be instantiated by
    f=A−D,   +=B+C,   −=B−C,   g=A+D.
On the Segre quadric the exact relation is
    f²+(+)²=g²+(−)².
The fourth reading B−C is the signed obstruction to a right triangle with readings (f,+,g). Swapping the two inputs negates it and fixes the other three. It vanishes iff the two projective inputs agree, since B−C=XW−YZ. Then on the diagonal (X,Y)=(Z,W)=(m,n) the readings become
    (m²−n², 2mn, 0, m²+n²).
Thus in this dictionary exponentiation is multiplication after identifying the two inputs (the diagonal), multiplication gives the four terms of the rank-one box, and addition/subtraction selects the visible sides and the hidden difference. The same identity follows from equal Gaussian norms of (X+iY)(Z+iW) and (X−iY)(Z+iW) for real inputs. It is stronger than assigning operations to three legs by analogy: it gives the exact squared defect away from the diagonal.

In the fruit tetrahedron the hidden reading is instead the signed conductance w, and the closed condition is the Schur return 0, not B−C=0. In the bracket tetrahedron the hidden object is the fourth site and the relation is a Plücker relation. These are distinct models. What transfers is a precise question: which signed readout, removed by the triangle projection, has to vanish or be retained to make the next inference valid?
