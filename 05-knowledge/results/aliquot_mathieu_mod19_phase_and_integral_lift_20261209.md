# The Baby–Monster period-20 seam: primitive sign, hexad geometry, and one common lift

**PROVED:** identical locked arithmetic actions on three different sign carriers; an exact defect count for a twisted hexad lift; a joint phase projector; and a determinant obstruction to odd heading moves in the same globally marked frame. **FINITE-EXACT:** shortest determinant-one lifts for three specified sign tests. No inference about a universal arithmetic definition or the aliquot dynamics of arbitrary inputs follows.

This extends, without repeating, the [period-20 and signed Mathieu shell](aliquot_period20_mathieu_hexads_signed_mod19_20261209.md), [complete Baby–Monster binary period classification](monster_baby_zsigmondy_leech_13_seam_20261209.md), [220/820 double-null aliquot filter](aliquot_220_820_double_null_log_zeta_20261209.md), and [mod-19 returns](factorization_9_4_hexagon_19_20261208/README.md). The [prime-power birth law](zsigmondy_clock_geometry_natural_numbers_20261209.md) and [same-frame height test](same_frame_integral_lift_height_dichotomy_20261209.md) distinguish the residual clock from its integral realization. The hexad carrier is the Witt design of [Bailey–Bray](https://webspace.maths.qmul.ac.uk/j.n.bray/Papers/DecM12/DecM12o.pdf); we use the archived exact shell and its centralizer, not a new claim about all twelve-point codes.

## 1. What period 20 actually adds

The classification is about **full support of \(2^n-1\)** in the primes dividing a group's order. It is not a classification of possible multiplicative orders at a single allowed modulus. In the old aliquot pair \(220=20\cdot 11\), \(820=20\cdot41\), the common kernel \(20\) has \(s(20)/2=11\) and \(\sigma(20)-1=41\). The half-period \(2^{10}\) fixes the mod-11 mark and flips the mod-41 sign. The exact period-20 birth factor is
\[
              \Phi_{20}(2)=2^8-2^6+2^4-2^2+1=205=5\cdot41 .
\]
Its two marks are of different kinds: \(41\) is a primitive prime, whereas \(5\) is a **precision birth**, since \(\operatorname{ord}_5(2)=4\) and \(\operatorname{ord}_{25}(2)=20\). Thus the Monster supplies the missing prime for the whole Mersenne denominator, but not the only local realization of that period. This parallels the \(n=6\) birth at modulus 9, except that 20 has both a new prime and an old prime with new depth.

For \(q=5,25,41\) use the carrier
\[
       \{1\}_{11}\ \times\ \{8^j: j\in\mathbb Z/6\}_{19}\
            \times\ \{+1,-1\}_q .
\]
Write \(r:j\mapsto j+1\) and \(t:\epsilon\mapsto-\epsilon\). For every one of the three \(q\)'s, the preserving powers \(2^k\) are precisely \(30\mid k\), the joint clock period is 180, and the basic tick is
\[
                    A=2^{30}\ \leadsto\ r^4t.
\]
Indeed the mod-11 lock needs \(10\mid k\), the mod-19 heading needs \(3\mid k\) with period 18, and the sign lane needs \(2\mid k\) for 5 or \(10\mid k\) for 25,41. In each sign lane \(2^{30}=-1\). The pure deck flip is \(A^3\) and the pure even heading return is \(A^4\). Thus **even the Baby prime 5, without a thickness lift, reproduces the full locked permutation representation**. Dropping the mod-11 lock separates the coarse clocks: at 5 the first preserving power is \(2^6\), acting by \(r^2t\); at 25 and 41 it is still \(2^{30}\), acting by \(r^4t\). The level-five observer erased a constraint that came back at 25.

The geometric sign at 41 remains different: in the archived [level-two supersingular calculation](session32_square_monster_20261023/monster/MONSTER_BABY_PRIME_PARTITION.md), the genuine pair is \(u^2=24\) over \(\mathbb F_{41}\), and Frobenius exchanges the two roots. On the sign charts 5 and 25 the chosen labels are simply \(\{+1,-1\}\); the swap is a multiplication, not that geometric Frobenius. The three sign carriers have the same locked permutation, not the same arithmetic origin.

## 2. Which signed lifts still preserve the hexads?

The inherited twelve hexads are \(H_{i,+}=F\triangle D_i\), \(H_{i,-}=H_{i,+}^c\) for the six named duads \(D_i\). Between different \(i\)'s, intersections are 4 on the same sheet and 2 on opposite sheets. For fixed \(i\), the complementary hexads are disjoint. On the six duads the Collatz six-odd return is identity; the six-even affine return on headings is \(r^4\), two 3-cycles. Both ordinary permutation parity and the Legendre symbol of the slope are unchanged. The nontrivial phase is of order three; the two-sheet deck sign is an independent observation.

Consider **all** set permutations compatible with a projected duad permutation \(\sigma\), of the form
\[
      H_{i,\epsilon}\longmapsto H_{\sigma(i),\,(-1)^{b_i}\epsilon},
      \qquad b_i\in\{0,1\}.
\]
If \(k\) of the six signs are flipped, exactly \(4k(6-k)\) unordered pairs of distinct hexads change intersection size, all by swapping 2 and 4. The only pairs affected are those with distinct duads whose two flip bits disagree; each such duad pair carries four unordered hexad pairs. Thus **the sharp cost of any nonuniform sign choice is at least 20 altered intersections**, attained at one flip (or five). This counts altered pairs, not new arithmetic periods. In the same-sheet signed Gram \(4I+2J\), the corresponding perturbation is \(2(vv^{\mathsf T}-\mathbf1\mathbf1^{\mathsf T})\) with \(v_i=(-1)^{b_i}\), and its operator norm is \(4\sqrt{k(6-k)}\). This follows from its trace zero and its nonzero eigenvalues on the span of \(v,\mathbf1\), or from the cosine \((6-2k)/6\). The unsigned six-duad reading sees none of this error.

Along a \(\sigma\)-cycle of length \(d\), summing the \(b_i\)'s modulo two determines whether the lift is two \(d\)-cycles or one \(2d\)-cycle. Consequently:

* A 12-cycle over the six-cycle \(r\) needs an odd sum of flip bits. It cannot preserve the shell intersections, and the least defect is exactly 20.
* For the even return \(\sigma=r^4\), the two 3-cycle signs can be both zero (four 3-cycles, the actual sheet-preserving lift) or both one (two 6-cycles, the locked binary lift). A lift with **one** sign odd gives one 6-cycle and two 3-cycles. This lies outside the intersection-preserving lifts, and again its least defect is 20.

Here the numerical coincidence \(20=4(6-1)\) is an independently derived incidence cost. It is not a proof of the arithmetic period theorem.

**Joint filter.** Let \(A=r^4t\) act on the twelve hexads; it has two regular six-orbits. The [aliquot polynomial](aliquot_220_820_double_null_log_zeta_20261209.md) \(P(z)=z(1-z)^2(1-3z)\) gives \(P(A^3)=-16(I-A^3)/2\): it reads sign, even with heading forgotten. To require **both** deck-odd and nonstationary heading, the exact projector in characteristic zero is
\[
       \Pi=\frac{(I-A^3)(2I-A^2-A^4)}6
           =\frac{2I+A-A^2-2A^3-A^4+A^5}{6}.
\]
The second factor divided by 3 annihilates the vectors constant on heading triples and fixes their complement. Thus the joint range has dimension 4, two primitive-six modes from each regular orbit. The six coefficients are precisely the Ramanujan row for order six. No shorter support in the group algebra of this cyclic action gives the same projector: the six powers are linearly independent on either regular orbit. This separates genuine sign and heading information rather than assigning a fictitious minus sign to the six-even slope.

## 3. A same-frame obstruction and three exact lift heights

Keep the projective anchors \(0,\infty\) at all three local charts, so that the mod-11 map fixing the mark \(1\) is projectively the identity. A proposed action \(r^a t^b\) asks for projective local multipliers \(1\) at 11, \(8^a\) at 19, and \((-1)^b\) at \(q\). A common integer unimodular matrix must have determinant \(+1\): modulo 11 an identity projectivity has square determinant, whereas \(-1\) is nonsquare. At 19 the number 8 is nonsquare, so such a lift is **impossible for odd \(a\)**, regardless of the arithmetic base. For even \(a\), all requested determinant classes are squares (including \(-1\) at \(5,25,41\)), so scaled determinant-one representatives glue by CRT and congruence surjectivity. Hence the exact accessible set of projective phases in the globally marked frame is the same six-element subgroup as the old locked binary action. If the mod-11 observer retains the point 1 but allows changes of the anchors, \(x\mapsto2-x\) fixes 1 and has determinant \(-1\); this removes the obstruction to odd headings. It is a different comparison, not a cheaper realization of the old one.

This is surjectivity on finite-level **arrows**, not a finite group action on integral frames. No nonidentity finite-order element of \(\operatorname{PSL}_2(\mathbb Z)\) reduces to projective identity at 11: for a determinant-one lift of a finite-order projectivity the possibilities for trace are \(0,\pm1,\pm2\), with trace \(\pm2\) only for central matrices in the finite-order case; reduction to scalar determinant-one at 11 forces trace \(\pm2\bmod11\). Thus the finite six-phase group has no section through this globally locked integral chart.

**Same real-frame cost of the pure deck flip.** Now impose the **exact frames** \(B\equiv I\bmod 11,19\), and at the sign modulus \(q\in\{5,25,41\}\) require projectivity \(x\mapsto-x\). Among determinant-one lifts, the minimum entry heights are respectively
\[
                           61655,\qquad 231782,\qquad 214644 .
\]
In particular the three arrows induce exactly the same permutations of the twelve signed hexads but have three different lift costs in the *same marked* real frame. These minima do not assert the cost after relaxing the exact identity markings to separate projective gauges.

An elementary certificate uses \(C=11\cdot19=209\), \(B=I+C X\), \(K=\det X\), and \(\operatorname{tr}X=-CK\), \(\operatorname{tr}B=2-C^2K\). At \(q\), the desired diagonal reduction is \((z,-z)\) for a square root of \(-1\), with off-diagonal entries zero. It follows that \(K\equiv 2C^{-2}\bmod q\). Given an explicit candidate height \(H\), the trace bound \(|2-C^2K|\le2H\) forces \(K=2,-8,-5\) in the three cases. For \(X\) write \(x=X_{11},\,y=X_{22}=-CK-x\). The congruences are \(1+Cx\equiv z\bmod q\) and \(xy-K\equiv0\bmod q^2\). For each allowed \((x,y)\), the off-diagonal entries of \(X\) are \(q b,q c\) with \(bc=(xy-K)/q^2\). Among factor pairs the smallest maximum absolute factor is obtained by the largest divisor at most the square root of the absolute product (take both zero for product zero). This is an exhaustive one-variable test. The winning integer matrices are:
\[
 \begin{pmatrix}-28423&27170\\61655&-58937\end{pmatrix},\quad
 \begin{pmatrix}231782&141075\\193325&117668\end{pmatrix},\quad
 \begin{pmatrix}214644&8569\\94259&3763\end{pmatrix}.
\]
For instance at 41 the trace of \(X\) is 1045. With \(z=9\), \(x=2+41a\) and \(y=1043-41a\); the product congruence reduces to \(10+16a\equiv0\bmod41\), so \(x\equiv1027\bmod1681\). Only \(x=1027,y=18\) fits the stated candidate height; \(z=-9\) swaps the diagonals. Then \(bc=11\). At 25 the allowed pairs in the height box are \((1109,563)\) and its swap, with \(bc=999\). At 5 the pairs up to swap have the following products and best resulting heights:
\[
\begin{array}{r|rrrrrrr}
bc&1510&1534&1639&1655&1718&1726&1747\\
H&157795&61655&155705&345895&897655&901835&1825615
\end{array}
\]
The full integer lift therefore distinguishes things that the finite permutation projector cannot. The architectural lesson is to keep the phase quotient, its genuine deck geometry, and the norm of one marked integral arrow as separate readouts.
