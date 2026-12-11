# The honeycomb sandpile spectral curve has a six-rank Frobenius gap

The [small-prime undivided honeycomb calculation](https://github.com/eliottcassidy2000/math/blob/1e23fbf9e44c1fdd52dcb397265eff9f322d8743/05-knowledge/results/ramanujan_honeycomb_torus_pfaffian_and_small_prime_critical_groups_20261211.md) uses a binary switch matrix and, at 3, a line in the character torus. For every p≥5, the next carrier is an explicit **nodal rational curve**. Its two normalization branches and its six boundary points give exact critical-group ranks on two square period covers.

Let q=p^f and let χ=χ_q(−3). For the cubic skeleton with two coordinate shifts and period group C_n², write r_p(n) for the dimension of its critical group modulo p. Then

    r_p(q−1) = q−6−χ,
    r_p(q+1) = q−χ.

The first is the split character torus and the second the norm-one character torus. The rank difference is exactly six for all q. Already at p=13 their rank counts do not tell the exponent: for n=14 the entire 13-primary group is (Z/169)^12.

## From the Fourier block to the marked curve

Both n=q±1 are prime to p, so integral Fourier diagonalizes over an unramified extension containing the n-th roots of unity. This preserves the multiplicity of elementary divisors. The block at (x,y) has diagonal 3 and off-diagonal entries −(1+x+y) and −(1+x^(−1)+y^(−1)). Since 3 is a unit, its nonunit elementary divisor is controlled by

    D(x,y)=9−(1+x+y)(1+x^(−1)+y^(−1)).

The trivial character contributes the one free factor, not a torsion rank. Thus r_p(n) is the number of zeroes on the two n-th-root coordinates minus one.

On D=0, the point (1,1) is a node with a distinguished pair of branches. Put x=1+u, y=1+tu. The numerator after multiplying by xy is

    −u²[2(t²−t+1)+t(t+1)u].

Away from the node, the inverse coordinate is t=(y−1)/(x−1), and the normalization map is

    x = −(t−1)(t−2)/(t(t+1)),
    y = −(2t−1)(t−1)/(t+1).

No torus point with x=1 other than the node is lost, by the equation at x=1. The six torus boundary parameters are ∞,0,−1,1,2,1/2, distinct in characteristic p≥5. The two node parameters solve t²−t+1=0, so Frobenius fixes both or exchanges them according to χ. In the split torus start with q+1 rational parameters, remove the six boundary parameters, remove the 1+χ rational branches of the node, then put the single rational node back. This yields q−5−χ torus zeroes.

## The norm-one Frobenius is a different marking

Inversion (x,y)↦(x^(−1),y^(−1)) acts on the normalization by ι(t)=(t−2)/(2t−1), because the slope of the inverted point is t x/y. A nonnode norm-one point is a parameter satisfying t^q=ι(t). The polynomial t^q(2t−1)−t+2 has degree q+1 and all roots simple: at a zero of its derivative one has t^q=1/2, leaving 3/2 rather than zero in the polynomial. Infinity is not a solution. All roots are in F_(q²), since ι is an involution over F_q. The boundary points are exchanged in three distinct pairs, ∞↔1/2, 0↔2, −1↔1; none solves the twisted equation. The two node branches are individually fixed by ι, so there are still 1+χ rational parameters to subtract and a single node to restore. This yields q+1−χ torus zeroes. The difference is literally the six marked punctures, not a change in genus.

At p=11 the ranks are 6 and 12 and the node branches are exchanged. This supplies a precise dictionary analogy with keeping two Frobenius-related marks before taking their common image: the nodal projection forgets the branch permutation. It is **not** the level-11 elliptic Hodge/Frobenius module, and supplies no across-prime gluing.

## A genuine second Smith layer at 13

For q=p, the norm-one lifts can be computed in the unramified ring (Z/p³)[w]/(w²−d), with d a quadratic nonresidue. For each nonzero residue z its prime-to-p lift modulo p³ is obtained by twice applying z↦z^(p²), since each application gains one p-adic digit toward its Teichmüller lift. Invert a lifted unit via the exponent p²−2. Compute the displayed D on all pairs of norm-one residues and ignore the trivial pair. The counts of valuations 0,1,2,≥3 are

    p=5, d=2: 29, 6, 0, 0
    p=7, d=3: 57, 6, 0, 0
    p=11, d=2: 131, 12, 0, 0
    p=13, d=2: 183, 0, 12, 0
    p=29, d=2: 869, 18, 12, 0

For instance at p=13, d=2, residues (3+2w,5+5w) lift to (341+1354w,1760+2098w) modulo 2197, giving D≡1521=9·13². All twelve nontrivial spectral zeroes at 13 have exact valuation two, so the rank-12 group really is (Z/169)^12. Thus the elementary-group conclusions at 2 and 3 do not carry over merely because the period index is prime to p.

For the first-layer formulas I also enumerated the two character tori at p=5,7,11,13,17,19,23,29,31 by finite-field multiplication. The rank pairs were (0,6), (0,6), (6,12), (6,12), (12,18), (12,18), (18,24), (24,30), (24,30) in that order.
