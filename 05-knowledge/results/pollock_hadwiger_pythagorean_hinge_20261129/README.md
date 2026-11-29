# The Pythagorean edge in Pollock's conjecture and the unit-distance problem

**Proved:** a same-center family of five-tetrahedral sums meets every residue class infinitely often but has density zero. Allowing two centers gives an exact, still open restricted inverse problem; separation at most two passes a complete check through \(10^7\). The geometric side gives an exact field criterion for closing two unit diamonds with a unit edge. Neither assertion solves the full conjecture it is drawn from.

## 1. Pollock: preserve the square shell, then change the center

Let \(T_n=\binom{n+2}{3}\), with \(T_0=0\) (a zero means omit that summand). For \(0\le a\le n\),
\[
 T_{n-a}+T_{n+a}=2T_n+(n+1)a^2.
\]
For two pairs at the same center, the square-sum edge \(a^2+b^2=c^2\) therefore gives the exact trade
\[
 T_{n-a}+T_{n+a}+T_{n-b}+T_{n+b}
 =T_{n-c}+T_{n+c}+2T_n \qquad(n\ge c).
\]
The fifth index is free and survives the trade. This is an equal-height move, unlike the [Walsh fixed-moment gap](../pollock_universal_gap_congruences_20261129/README.md), which keeps the first two moments and changes the cubic sum. At \(3,4,5\) the common four-term height at \(n=5\) is 290.

With centers \(n,n+e\) (\(e\ge0\)), the four ways to allocate the leg or hypotenuse offsets \((5,0),(4,3),(3,4),(0,5)\) give **exact differences** \(0,9e,16e,25e\) from the same base \(2T_n+2T_{n+e}+25(n+1)+T_t\). In particular swapping the two legs moves by \(7e\); the gap is \(e(16-9)\), not a modular coincidence with the Chan–Pak hole. The formula works for every Pythagorean edge with the corresponding two squares substituted.

### Local universality does not certify absolute coverage

At equal centers the image is
\[
        N=4T_n+(n+1)(a^2+b^2)+T_t,\qquad 0\le a,b\le n .
\]
**This image meets all residue classes infinitely often.** Put \(F(x)=(x^3-x)/6\), \(k=n+1\), \(y=t+1\). For a modulus \(M\), choose \(k\equiv1\pmod{6M}\), so \(4F(k)\equiv0\pmod M\). It remains to solve \(F(y)+a^2+b^2\equiv r\pmod M\). For \(p\ge5\) dividing \(M\), take \(y=1\) or \(2\) locally, so \(r-F(y)\ne0\pmod p\). Every nonzero residue is a sum of two squares over \(\mathbb F_p\): the sets of squares and \(r-F(y)\) minus squares each have \((p+1)/2\) elements and intersect. A nonzero coordinate gives a nonzero derivative, so one-coordinate lifting solves the prime-power equation. At 2 or 3 use \(a=b=0\) locally: respectively
\[
 F(2z)=(4z^3-z)/3,\qquad F(3z)=(9z^3-z)/2
\]
are bijective mod every power of the respective prime by induction on digits (linear mod the prime, unit derivative). Combine \(a,b,y\) by CRT, using one extra digit in the modulus for \(y\) at 2 or 3 to account for the division by 6. Pick nonnegative offsets and \(y\ge1\), then send \(k\) to infinity along its progression to meet the index constraints. This is an independent example of the difference between [the repo's modular Pollock selectors](../pollock_49_square_phase_two_guard_20261129/README.md) and an exact selector.

**Nevertheless the image is density zero.** If \(N\le X\), both \(n\) and \(t\) are \(O(X^{1/3})\) and the offset norm is at most \(2n^2\). The [Landau–Ramanujan estimate](https://msp.org/ant/2023/17-3/ant-v17-n3-p06-p.pdf) bounds the distinct norms by \(O(1+n^2/\sqrt{\log(2+n)})\). Sum over \(n\), then multiply by the bound on the number of fifth indices. The result is \(O(X/\sqrt{\log X})\); for instance split the \(n\)-sum at \(X^{1/6}\). If only square norms from the Pythagorean trades are used, there are \(O(n+1)\) norms per center and the bound improves to \(O(X^{2/3})\). This counts distinct targets, not the lattice points on the circles in the [earlier Gauss-circle computation](../pollock_gauss_circle_gap_spectrum_20261129/README.md). It rules out a same-center proof of absolute Pollock coverage even though no congruence can disprove that template.

### The smallest successful finite relaxation so far

For fixed \(n,e,t\), put \(k=n+1\) and \(R=N-2T_n-2T_{n+e}-T_t\). Solve
\[
      e b^2\equiv R\pmod{k},\qquad
      a^2=\frac{R-(k+e)b^2}{k},\quad 0\le a\le n,\quad 0\le b\le n+e.
\]
The quotient must be an actual nonnegative square, not just a residue. For example 27 has no equal-center or gap-one witness, but gap two gives \((1,1,2,4,1)\); 33 needs gap one and has \((1,1,1,3,4)\).

The [complete bounded census](centers.cpp) gives:

| Allowed integer center gaps | Distinct positive targets \(\le10^7\) |
| --- | ---: |
| 0 | 9,998,747 |
| 0 or 1 | 9,999,985 |
| 0, 1 or 2 | 10,000,000 |

The 15 misses with gaps 0–1 are \(21,27,46,53,98,118,163,203,887,1062,1083,1117,1318,3118,3778\). The algorithm visits precisely all centers whose base is at most \(10^7\), bounded offsets, and all fifth summands small enough, so it is exhaustive for the template. Even the equal-center template misses very few numbers here despite its proven zero density. The gap-two census gives a concrete candidate strengthening of the [five-tetrahedral conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral): can the two integer centers always be at distance at most 2? There is no asymptotic coverage claim for it.

## 2. Hadwiger–Nelson: rational Pythagorean moves alone cannot force a third color

A primitive rational unit step \((a/c,b/c)\) has \(c\) odd, with one of \(a,b\) odd and the other even (reduce \(a^2+b^2=c^2\) mod 4). On the ring \(L\) of rationals with odd denominator, the color \(x+y\bmod2\) on \(L^2\) changes on every unit edge. Any rational unit edge stays within a coset of \(L^2\), so choose an origin in each coset to obtain a two-coloring of \(\mathbb Q^2\). This is the usual rational obstruction, here written in the square-sum leg coordinates. A single equilateral unit triangle already requires \(\sqrt3\): the determinant of its two unit side vectors has absolute value \(\sqrt3/2\).

### The missing square root for two glued diamonds

An open unit diamond consists of two equilateral unit triangles along a common edge. Its nonadjacent tips have squared separation 3. Put one tip of two diamonds at the same origin, and write \(u,v\) for their other tip vectors. Let the squared separation of the two far tips be \(D\). The Gram determinant forces
\[
    u\cdot v=3-D/2,\qquad
    \det(u,v)^2=3D-D^2/4 .
\]
Conversely, given \(u\) of squared length 3 in a real coordinate field \(K\), a second tip at squared distance \(D\in K\) exists in \(K^2\), for \(0<D<12\), exactly when \(\sqrt{D(12-D)}\) belongs to \(K\). Write \(v=(1-D/6)u+\sqrt{D(12-D)}\,Ju/6\), with \(J\) a right-angle rotation. This condition is independent of the starting direction. In the rational-rotation parametrization \(D=12t^2/(1+t^2)\), analogous to the ordinary Pythagorean parametrization, \(D=1\) forces \(t^2=1/11\). No rotation by a rational Pythagorean pair can close this unit seam.

For the unit connector \(D=1\), both \(\sqrt3\) (the diamond) and \(\sqrt{11}\) (the determinant) are therefore necessary in **any real coordinate field of this spindle**. They also suffice. For the seed \(3,4,5\), take
\[
     u=\sqrt3(3/5,4/5),\qquad v=(5u+\sqrt{11}\,Ju)/6.
\]
For each tip \(w=u,v\), its two diamond joints are \((w\pm Jw/\sqrt3)/2\). The resulting seven points have exactly the eleven unit edges of the Moser spindle; the [rational field replay](pollock_hinge.py) checks all pairwise distances without rounding. In a three-coloring the shared side of each diamond uses two colors and forces its two tips to share the third; the common tip would force both far tips the same color across their unit edge. Four colors suffice. This recovers the known spindle obstruction, not a new planar lower bound. [Madore's result](https://arxiv.org/abs/1509.07023) also shows why simply using arbitrarily many rationally rotated \(\mathbb Q(\sqrt3)\) diamonds cannot work: the whole coordinate plane over that field is 3-colorable. For the full plane, see [de Grey's separate five-color lower-bound construction](https://arxiv.org/abs/1804.02385).

## 3. What actually transfers

In the [elliptic square-sum test](../torsion_thresholds_square_sum_20261129/README.md), \(9+16=25\) supplies the square root needed to halve a torsion point. In Pollock, the same equality makes a cubic four-term trade, but equal centers restrict the absolute spectrum to binary norms. In the unit-distance problem, rational Pythagorean directions build local pieces, but a **different** square root is forced when the last join is specified. These are three explicit constraints rather than a shared numerical prediction. The useful next targets are the integer square-root quotient in the gap-two Pollock selector and a unit-distance construction that gains new coloring constraints after enlarging the coordinate field.

## Replay

    python3 -B pollock_hinge.py
    g++ -O3 -std=c++17 centers.cpp -o /tmp/tetra-centers
    /tmp/tetra-centers 10000000
