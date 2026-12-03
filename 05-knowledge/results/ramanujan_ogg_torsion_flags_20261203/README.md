# Ramanujan's level 58, supersingular flags, and two nine-tiling nodes

## 1. Separate the two CM inputs

The displayed Ramanujan series is the \(58=2\cdot29\) specialization; the close integer and the Chudnovsky series use discriminant \(-163\). See [Zhao, §§1–2](https://doi.org/10.1017/S1446788718000599), [Ern and Wangsa, §4](https://arxiv.org/html/2411.15803v1), and the earlier [Heegner and cube-root phase computation](../ramanujan_heegner7_trivial_cycle_20261006.out). Both are modular, but they are not the same modular evaluation.

Write \(u=(5+\sqrt{29})/2\). Then \(u^2=5u+1\), \(N(u)=-1\), \(u^3=70+13\sqrt{29}\), and \(u^6=9801+1820\sqrt{29}\). This is the same recursion template as the golden unit \((1+\sqrt5)/2\) with coefficient \(1\) replaced by \(5\); the corresponding norm-one steps have traces \(3\) and \(27\). Weber's value is \(g_{58}^2=u\), and Zhao's hypergeometric argument is \(99^{-4}\). Here \(9801=99^2\), \(396=4\cdot99\), and \(26390=29\cdot910=2\cdot5\cdot7\cdot13\cdot29\); the slope comes from the \(\sqrt{29}\)-coefficient \(1820=2\cdot910\). The intercept \(1103\) is prime, but its role is the special modular derivative value in Zhao's (2.2), not its primality. The same proof treats our divisor-balance address \(84\) in the companion series with CM parameter \(37\), a separate evaluation.

Exact Gaussian identity:
\[
 (3-7i)(5+12i)=99+i,\quad 3-7i=(1-i)(5-2i),\quad
 5+12i=(3+2i)^2.
\]
Thus \(99^2+1=58\cdot13^2\) joins the two actual odd Moore degrees \(3,7\) to the Hoffman–Singleton triple \((5,12,13)\). The \(29\) factor has the primitive triple \((21,20,29)\) as well: \((5+2i)^2=21+20i\). These are Gaussian norm identities, not a criterion for Moore graphs or path counts. The earlier \(\Gamma=5^2+5^2+7^2=99\) and a protected switch gain \(396\) are weaker numerical matches. The Pell equation also gives an infinite Gaussian test rail: for \(x+y\sqrt{58}=(99+13\sqrt{58})^{2k+1}\), one has \(13\mid y\) and \(x\equiv(-1)^k99\pmod{169}\), by expanding the power. Thus \(x+i\) is divisible by \(5+12i\) at even \(k\) and by \(5-12i\) at odd \(k\).

Put \(Q=(x+y+z+1/(xyz))/4\) and \(G(t)=\operatorname{CT}(1-tQ^4)^{-1}\). Only equal inventories of the four tetrahedral steps can return, so \([t^n]G=(4n)!/(4^{4n}(n!)^4)\), with the empty walk at \(n=0\), and the first return has \(4!=24\) possible orders. Ramanujan's series is \(2\sqrt2/9801\) times \((1103+26390t\,d/dt)G\) evaluated at \(t=99^{-4}\). The operator marks one of the \(n\) units of size, not one of the \(4n\) steps without rescaling. This is the exact analogue of the earlier fibre-size differentiation; the equal-inventory condition is a transfer-state condition, not an identity of Hamiltonian counts. Stirling/term ratios give \(4\log_{10}99\approx7.98\) asymptotic digits per term.

## 2. The other CM input and the arithmetic primes

For \(\tau=(1+i\sqrt{163})/2\), \(j(\tau)=-640320^3\); \(q=-e^{-\pi\sqrt{163}}\). In \(j=q^{-1}+744+196884q+\cdots\), \(q^{-1}\) gives the large exponential and the constant \(744=3\cdot248=24\cdot31\) explains its offset. The gap from below is \(196884e^{-\pi\sqrt{163}}+O(e^{-2\pi\sqrt{163}})\), approximately \(7.499274\cdot10^{-13}\). Moonshine uses \(j-744\), so \(196884=1+196883\) is a representation-dimension phenomenon, not a claim about 744.

The primes in these two exact factorizations do have a modular meaning:
\[
 640320=2^6\cdot3\cdot5\cdot23\cdot29,\qquad
 640320^3+1728=163(2^3 3^3 7\cdot11\cdot19\cdot127)^2.
\]
Away from 2 and 3 these are precisely the primes where the CM j-address collides with \(0\) or \(1728\), respectively. The first set \(\{5,23,29\}\) is all Ogg; the second \(\{7,11,19,127,163\}\) contains two non-Ogg primes, including the Mersenne prime \(127\). By the trace test in the checker, \(p=163\) has 14 supersingular j-values but only \(98,127\) are rational; the CM address reduces to \(98=1728\bmod163\). At \(1103\) the analogous counts are \(93\) and \(23\); these examples have 6 and 35 Frobenius pairs. A fixed individual address need not imply global genus zero.

## 3. An optimal tournament defect for an involution

For an involution \(s\) of a finite vertex set, minimize the number of *unordered edges* where orientation and its \(s\)-transport disagree. The minimum is exactly the number of 2-cycles of \(s\). Each traded vertex pair forces a disagreement on its own edge; edges between fixed vertices cause none; each remaining edge orbit has length 2, and orienting one edge fixes the orientation of its mate. If instead the requested transport is converse, the minimum is \(\binom f2\), where \(f\) is the number of fixed vertices. The same proof makes these constructions explicit. Thus ordinary and converse preservation read different features of the very same permutation.

For supersingular \(j\)-points, Frobenius is an involution and the first defect equals \(g(X_0(p)^+)\) by [Ogg's node-pair argument](https://celebratio.org/Ogg_AP/article/1157/). The same split applies to level-2 flags and their Fricke quotient (genus zero of the respective unglued base curves). In tournament language Ogg means *zero defect on the underlying objects*, not that their flags all have zero defect.

Here is a concrete connection between the two CM inputs. Let \(x=(\eta(\tau)/\eta(2\tau))^{24}\), \(j=(x+256)^3/x^2\), \(w_2:x\mapsto4096/x\) ([Hauptmodul formula](https://people.math.harvard.edu/~elkies/M263.12/index.html)). For \(p=29\), write \(h^2=2\) over \(\mathbb F_{29^2}\). The three supersingular \(j\)-values and their *distinct* coarse level-2 flag addresses are:
- \(0: 5\).
- \(2: 13,\ 2\pm11h\).
- \(25: 6,\ 17\pm8h\).

Frobenius has 2 transpositions on these 7 points. The Fricke map exchanges \(5\) with \(13\), fixes \(6\), and sends \(2\pm11h\) to \(17\pm8h\), respectively. The quotient coordinate \(t=x+4096/x\) gives \(12,18,19\pm19h\), so one Frobenius transposition remains. The defect profile is \(0,2,1\), on \(j\), flags, and folded flags. This gives the 29-specific version of the earlier [coarse-fixed does not mean mark-fixed computation](../session97_overnight_arithmetic_carriers_20261029/frobenius/check_hasse_quotient.py), consistent with 29 being Monster but not Baby Monster or \(M_{24}\).

The two CM inputs go to different vertices of this exact diagram. The discriminant −163 address lands at \(j=0\), by \(29\mid640320\). At the 58 specialization put \(\tau=i/\sqrt{58}\); Zhao's (1.15), (2.1) give \(x=64u^{-12}\). The conjugate class is \(4096/x=64u^{12}\); the reduced forms of discriminant \(-232\) are precisely \([1,0,58],[2,0,29]\). Since \(u^6\equiv9801\equiv1\bmod\sqrt{29}\), both addresses reduce to \(x=64\bmod29=6\), the fixed flag over \(j=25\). At that vertex the other two flags are exchanged. The fixed Fricke port does not make the remaining two rational.

## 4. What the PPVW and metagraph comparison actually preserves

The [PPVW §8.3 table](https://jvoight.github.io/articles/bounded-ranks.pdf#page=23) is a family-growth heuristic: \(1+\lfloor24/d_T\rfloor\) when the counting exponent is \(1/d_T\). Thresholds \(5,7,9,13,21\) have multiplicities \(3,1,2,1,1\); \(C_4\) is at 7, \(C_7\) at 3, and \(C_3,C_2^2\) at 9. It is not an unconditional maximum rank. Compare the earlier [square-sum torsion carrier](../torsion_thresholds_square_sum_20261129/README.md) and [three mixed nodes](../chanpak_shared29_midpoint_20261129/ARITHMETIC.md).

The alternating-integer-matrix idea suggests a finer invariant on the metagraph. A tournament skew matrix \(S\), with off-diagonal entries \(\pm1\), has mod-2 reduction \(J-I\). An even-size principal submatrix is therefore invertible mod 2. In particular over characteristic 0 the matrix rank of a whole tournament is always maximal for its parity, so the literal PPVW nullity cannot distinguish classes. In odd order \(n\) instead use the signed Pfaffian cofactor vector \(v_i=(-1)^i\operatorname{Pf}S_{\widehat i}\). It is a kernel vector, by Pfaffian Laplace expansion. Absolute values up to permutation survive relabeling, converse and Seidel switching. In the five-site census the two nine-tiling nodes have respectively:
- one blue tiling, mask 4: \(H=9,\ |\operatorname{Aut}|=1\), Pfaffian multiset \(1,1,1,1,1\), mod-3 kernel support 5.
- three blue tilings, mask 26: \(H=9,\ |\operatorname{Aut}|=1\), Pfaffian multiset \(1,1,1,3,3\), mod-3 kernel support 3.

The mask uses 0-based free pairs in lexicographic order, fixed arcs \(i\to i+1\), bit 1 reverses that arc from increasing order. Both nodes have score multiset \(1,1,2,3,3\), and both have actual mod-3 nullity 1 since a 4-row minor is nonzero. A 4-vertex Pfaffian has magnitude 3 exactly for a directed triangle plus an external source or sink, as checked on the 64 boards. Thus the support difference is the disappearing deletion cards; it is not a new congruence excluding 7 or 21. A group-theoretic check of the analogy is to use local tests other than the original PPVW threshold, rather than identify the two nines by rank alone.

**Four Ogg tests and one intrinsic bit recover all 15 torsion labels**, in the following precise local sense. For \(p\ge5\) Ogg, define a pass when \(T\) embeds in \(E(\mathbb F_p)\) for *some* supersingular \(E/\mathbb F_p\). This is equivalent to \(|T|\mid p+1\) for Mazur's groups. Necessity: trace zero implies order \(p+1\). The rational group has at most two invariant factors; the smaller divides \(\gcd(p-1,p+1)=2\) by the Weil pairing. For \(p\equiv1\bmod4\) it must be cyclic. For \(p\equiv3\bmod4\), \(y^2=x^3+ax\) is supersingular; selecting \(-a\) square or nonsquare realizes the noncyclic or cyclic group, respectively. This also proves sufficiency for every noncyclic entry \(\mathbb Z/2\times\mathbb Z/(2k)\) whose order divides \(p+1\). These are local realizability tests, not a single rational elliptic curve simultaneously covering the examples. The Ogg condition is useful for choosing markers and ensures rational coarse addresses; the elementary group-order test applies more generally whenever the required supersingular models exist.

At \(p=11,29,31,71\) the four-bit codes partition the rows as follows (bit order as listed):
\[
\begin{array}{c|c}
1111&C_1,C_2\\
1101&C_3,C_6\\
1011&C_4,C_2^2\\
0100&C_5,C_{10}\\
0000&C_7\\
0011&C_8,C_2\times C_4\\
0001&C_9\\
1001&C_{12},C_2\times C_6\\
0010&C_2\times C_8
\end{array}
\]
An extra bit \([\dim_{\mathbb F_2}T/2T=1]\) separates every surviving pair. Four prime tests are minimal to achieve the full nine-pattern partition from the odd Ogg tests \(p\ge5\), since three binary tests yield at most eight patterns, and the checker confirms that the four chosen primes already attain the partition of all 13 eligible primes. No tests of this particular type alone ever separate \(C_4\) and \(C_2^2\), or \(C_3\) and \(C_6\). At 29, where the group order is the squarefree 30, \(C_3\) passes and \(C_2^2\) fails, separating the two threshold nines independently of PPVW. The bits are unrelated to the numerical value of a family rank; the useful analogy to marked tournament viewpoints is a concrete probe that survives one quotient and can disappear in another.

Run the [exact checker](check.js) with `node check.js`.
