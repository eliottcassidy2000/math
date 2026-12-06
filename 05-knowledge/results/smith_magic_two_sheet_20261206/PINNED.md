# Fold the pinned Smith splice to an elliptic test

This is a refinement of the [pinned-line arithmetic](../magic_square_marked_splice_20261206/SURVEY.md), not a solution or a completeness claim for the elliptic sieve. See [SMITH.md](SMITH.md) for the exact signed wiring. The common operation is folding marked pairs by a reflection while retaining the information needed to lift; the elliptic curve is not the spectrum of the physical unit-resistor graph.

## Exact reflection and its quotients

Fix a center line (m−d,m,m+d) of positive rational squares and 0<d<m. Its completions have three missing pairs
`q_i±λ_i t`: for an axis q=(m−d,m,m+d), λ=(1,1,1); for a diagonal q=(m−d/2,m+d/2,m), λ=(1,1,2). Let the six roots be u_i,v_i; the actual arithmetic requires all six square equations. Positivity is |t|<min_i q_i/λ_i. Coincidences are still removed separately.

On the genus-49 curve the simultaneous reflection σ exchanges u_i and v_i and sends t to −t. The quotient has **genus 23**. Its eight geometric fixed points are over t=0: each pair must have equal roots, giving two choices for each pair. There are no fixed points at infinity because u_i/v_i→±i at every point above infinity, and reflection inverts this ratio. No other base points are fixed. Riemann–Hurwitz gives 96=2(2g−2)+8.

First forget simultaneous sign in each pair, retaining z_i=u_i v_i. This is the genus-5 norm quotient z_i²=q_i²−λ_i²t² from the previous session. On this quotient σ fixes the z_i and flips t. Set

    X=−t², r_i=−q_i²/λ_i², w_i=z_i/λ_i.
    w_i²=X−r_i  (i=1,2,3).

Now the base has only **three** finite branch points and one at infinity, each with inertia two, in a connected cover of degree eight. Its smooth projective model has genus one. The finite branch points are distinct because the positive q_i/λ_i are distinct in both admissible pin geometries. From this genus-one curve the product Y=w₁w₂w₃ maps to the explicit elliptic curve

    E: Y²=(X−r₁)(X−r₂)(X−r₃).

The degree-four map is the quotient by the even sign changes of w. Choose any rational point above infinity as origin (the ratios w₂/w₁,w₃/w₁ tend independently to ±1). Its deck group is (Z/2)² acting by translations: the map of genus-one curves is an isogeny, and any deck automorphism fixing the kernel origin is trivial. Thus its kernel is the full two-torsion of the source. The map factors through [2] and an isomorphism over Q. Equivalently, for finite X not at a branch point the three differences X−r_i are all rational squares if and only if (X,Y) is a rational **double** on E. This is the full-rational-two-torsion duplication test, seen directly by the two-sheet quotient. Standard 2-descent gives the same criterion.

## The lifting algorithm is necessary and sufficient

1. Find a point P∈2E(Q) with X(P) a negative rational square in the positivity interval −min(q_i/λ_i)²<X(P)<0. Recover t from X=−t². Zero t repeats entries, so is excluded.
2. Recover the three rational norm roots. On a nonzero pair, q_i+λ_i t and q_i−λ_i t have square product. Recovering the actual square roots is therefore equivalent to requiring the **three separate classes** [q_i+λ_i t] to be trivial in Q*/Q*². This condition is independent of the sign chosen for t once the norms pass.
3. Test nine distinct entries and unfold the board. The conditions are sufficient; denominators of the nine roots can be cleared by common scaling.

The steps are not redundant: doubling tests the three **norms**, not the three **individual classes**. Searching all rational points on E, or merely imposing a real sign at the quotient, does not solve the pinned problem.

For an explicit one-coordinate version, write the monic cubic as X³+A X²+B X+C and Q=(x,y), y≠0, P=2Q. The identity

    X(P)=((x²−B)²−4C(2x+A))/(4y²)

means that the first height test asks whether 4C(2x+A)−(x²−B)² is a square with the prescribed range; its square root is ±2yt. This describes the same rational square pullback, not a replacement for membership of Q in E(Q) or for the three classes.

## Both elliptic curves for the old (1,25,49) seed

Here m=25,d=24. Elementary changes of variables yield:

| pin | quotient model | required elliptic coordinate | boundary double at t=0 | one rational half |
|---|---|---|---|---|
| axis | y²=x(x+39)(x+150) | x=(1−t²)/16 | (1/16,1225/64) | (72,−1332) |
| diagonal | y²=x(x+51)(x+4851) | x=625−4t² | (625,48100) | (49,−4900) |

For the axis, set x=(X+1)/16 and y=Y/64. For the diagonal, x=4X+625 and y=8Y. These explicitly identify the elliptic problems underlying the earlier pinned-29 sieve. Neither displayed point is a new magic square. On the axis t=0 has repetitions; on the diagonal it also fails the individual squareclasses at 13 and 37 despite passing the doubling gate. To finish even this pinned case, determine the non-boundary rational square-coordinate doubles in the two indicated intervals, and apply the three-class lift. Faltings gives finiteness of the earlier genus-49 problem, not this list. The genus-one descent makes a practical next attack possible by descent and a Mordell–Weil sieve on the square pullback (genus five); it does not guarantee that these methods close the list.

## Exact rank on both old-seed elliptic curves

Both displayed elliptic curves have **Mordell–Weil rank two over Q**. This is an elementary two-isogeny descent, not a heuristic rank estimate. For the curves in the table, write E(A,B): y²=x(x²+A x+B); its two-isogenous curve has (A',B')=(−2A,A²−4B). The descent map sends a point to the squareclass of x, with O mapping to 1 and (0,0) to B. Its image is the quotient by the dual isogeny image. Since E here has full two-torsion, the forward isogeny already hits the kernel of the dual. Therefore 4·2^rank equals the product of the two descent image sizes. This is the usual [2-isogeny descent](https://www.m-hikari.com/imf-2010/21-24-2010/spearmanIMF21-24-2010.pdf#page=3) formula.

To bound each image above, a candidate squarefree d has to divide B up to sign and admit coprime U,V with

    N² = d U⁴ + A U²V² + (B/d) V⁴.

At a prime-power modulus, U or V is a unit, so normalize one to 1 and check both normalized quartics. Using just 49,81,121,256 gives the following complete *upper* lists, reproduced exactly by the short replay:

| model (A,B) | surviving squarefree classes | upper size |
|---|---|---:|
| (189,5850) | 1,2,5,10,13,26,65,130,−3,−6,−15,−30,−39,−78,−195,−390 | 16 |
| (−378,12321) | 1 | 1 |
| (4902,247401) | 1,21,561,1309,−11,−231,−51,−119 | 8 |
| (−9804,23040000) | 1,15 | 2 |

The upper bounds are attained. On the axis curve, (0,0),(−39,0),(−120,540),(−78,468) supply the independent classes 26,−39,−30,−78. On the diagonal curve, (0,0),(−51,0),(−3696,124740) supply independent classes 561,−51,−231; on its isogenous curve (240,70560) has class 15. These are actual rational points (all checked as integers), so the image sizes are 16·1 and 8·2 respectively, giving rank two in both cases.

The boundary doubles also land at different levels of the multiplication-by-two tower. The axis half (72,−1332) has class 2, not among the torsion adjustments 1,26,−39,−6, so the axis boundary point is **not** a quadruple. The diagonal boundary point is a **quadruple**, since doubling (1309,−104720) gives (49,−4900). It is not an octuple: (1309,−104720) has class 1309, outside the 2-torsion adjustment set 1,561,−51,−11, and the other choices of quarter can differ by rational 4-torsion. There is no rational 4-torsion on this curve, since none of its nonzero 2-torsion points has trivial x-squareclass. The distinction compares actual rational divisibility, not a rank estimate or a proof that all norm points are boundary points.

These ranks make an unspecialized rank-one elliptic shortcut unavailable for both pins. They are useful inputs to an unramified descent or a sieve on the genus-five pullback, where the two-coordinate group still has to satisfy the actual rational height condition.

## Split the remaining genus-five Jacobian before attacking it

Write s_i=q_i/λ_i, so the norm square roots are sqrt(s_i²−t²). The character decomposition of the three independent sign changes gives three genus-one factors from the three two-root products and one genus-two factor from the three-root product. The latter splits under t↦−t and its composition with the hyperelliptic involution; their invariant differential lines (t dt/y and dt/y) span its differentials. Thus over Q the norm Jacobian is isogenous to **five elliptic curves**:

- For each pair 0<a<b from {s_i}, a factor y²=x(x+(b−a)²)(x+(b+a)²). To get it from y₀²=(a²−t²)(b²−t²), use z=1/(t−a), w=y₀ z², L=−2a(b²−a²), x=L(z+1/(2a)), y=Lw.
- From the three-root product, the previously computed E and its companion Z²=s∏(s_i²−s), with s=t². In the companion substitute u=1/s, v=Z/s² to get v²=∏(s_i²u−1), another elliptic model with full rational two-torsion.

This is the circuit-level benefit of retaining all three labelled norm packets. The single product curve E is sufficient to test a **candidate** double, but the five factors describe the arithmetic left when solving for a rational t. The next computational target is the ranks and Mordell–Weil lattices of the other four factors for each pin, followed by a coupled sieve. An isogeny of Jacobians does not turn arbitrary independent elliptic points into points on the genus-five curve.
