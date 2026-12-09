# The second Chan–Pak gap: a Latin frame for the 19→23 jump

**Proved and replayed:** an exact six-vertex Latin normalization for all low strong counts, a single physical reversal \(19\to23\) that changes **only** the disjointness contribution, two different 23-path boards whose whole ordered-slot polynomial is congruent mod 24, and a marked-apex move that nevertheless separates those two counts by 2. Separate integral and Collatz lanes show precisely what the shared three-row Latin projection forgets. The global Chan–Pak conjecture, global absolute shtukas, and Collatz remain open.

Prior anchors: the [first strong gap and all-order 7 argument](../prime_ending_collatz_wheel_currents_20261209/ASYMPTOTIC_AND_GAP.md), [odd-cycle packing profiles](../forbidden_21_profiles_kps.out), [square-sum Latin trades](../chanpak_square_latin_trades_20261122/PROOF.md), [relative matching-row cycle types](../chanpak_switching_divided_powers_20261122/LATIN-CYCLE-TYPE.md), [return-ring transforms](../chanpak_return_ring_order_intervals_20261209/README.md), [the two-minor repair](../ternary_parent_signed_cofactor_shtuka_20261209/README.md), [the guarded Collatz slots](../guarded_ternary_collatz_reciprocity_998001_20261209/README.md), and [the 65 signed reflection contracts](../sixtyfive_double_orientation_moore_square_covers_20261209/COLLATZ_REFLECTIONS.md). Primary results used are [Chan–Pak](https://arxiv.org/abs/2308.10214), [Grinberg–Stanley](https://arxiv.org/abs/2307.05569), and [Busch’s bound](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3).

## 1. The six-site Latin address isolates the entire 21 question

Hamiltonian paths through linearly ordered strongly connected components factor. Thus a hypothetical count 21 requires a strong component of count 21, unless it factors through a component of count 7, already impossible. Busch's strong lower bound \(H\ge5^{(n-1)/3}\) gives \(H\ge25\) at every strong order at least seven. Through five sites the maximum is 15 (the earlier complete order-five census). So only strong six-site boards matter; this incorporates the known exclusion logic rather than claiming the exclusion of 21 is itself new.

Fix a Hamilton cycle of a strong six-site tournament, with alternate shores \(A_i,B_i\) for \(i\bmod3\). In the cyclic \(3\times3\) **difference Latin square** of cross pairs, two matchings are pinned by the rim:
\[
             A_i\to B_i,\qquad B_i\to A_{i+1}.
\]
The third matching is \(A_i,B_{i+1}\); write \(c_i=1\) when it points from A to B. Each shore has three internal chords. Rotating the rim by two places cyclically permutes the three \(c_i\); by one place exchanges the shores and complements the third-matching directions while shifting their labels. Consequently every strong order-six board is covered by two templates: \(c=000\) or one designated 1, with \(2^3\) choices of internal chords on each shore. This is a frame with 128 addresses, not 128 isomorphism classes. The three rows are genuine matchings; assigning their orientations does **not** make the tournament automatically obey a Latin-trade transfer on Hamiltonian counts.

The cycle profile formula at six sites reads
\[
 H=1+2(c_3+c_5)+4d_{33},
\]
where \(d_{33}\) counts unordered disjoint pairs of directed triangles. No three disjoint cycles fit. The Latin frame gives a small score check before counting any five-cycles. In \(c=000\), \(c_3=6+e_A+e_B\), where \(e_A,e_B\) indicate that the respective shore is cyclic. In the singleton template \(c_0=1\), let \(a\) be the internal score of \(A_0\), and \(b\) the internal score of \(B_1\). The cross scores are \((2,1,1)\) on A and \((2,1,2)\) on B, so \(c_3=6-a+b+e_A+e_B\). These follow from \(\binom63-\sum_v\binom{d^+(v)}2\). In particular all cases \(c_3\le5\) have both shores transitive, with \((a,b)=(2,0),(1,0),(2,1)\); two internal orders per specified score give just twelve candidates in that low triangle sector.

Here is the **complete compact certificate**. For the two templates, enumerate the two 3-bit shore orientations, count \(c_5,d_{33}\) by closing paths on unused vertices, and cross-check by subset path DP. This gives possible Hamilton counts by \(c_3\):
\[
\begin{array}{c|l|l}
 c_3&c=000&c_0=1\\\hline
4&-&15,17\\
5&-&19,23,27\\
6&29,31,33,37&23,25,29,31,33,37\\
7&37&33,37\\
8&45&41,43,45
\end{array}
\]
Thus 21 is a missing value within the six-site packing grammar, not merely a product \(3\cdot7\) whose factors happen to be awkward. The multiplicative and large-order arguments then make the finite obstruction global.

## 2. A physical micro flip and a physical macro flip

For five vertices start with outgoing masks \([22,28,24,17,0]\), a strong four-card core followed by a terminal singleton. Reversing the arc \(2\to4\) gives masks \([22,28,8,17,4]\). The starting board has exactly two triangles and no pentagon. The flip adds the triangle \(2\to3\to4\to2\) and the five-cycle \(0\to1\to4\to2\to3\to0\). This is the **5→9** jump as two new individual odd cycles. Two disjoint odd cycles cannot yet fit.

Now label the six-site shores \(A_0,A_1,A_2,B_0,B_1,B_2\) by \(0,\ldots,5\). One precise **19→23** jump is:
\[
\begin{array}{c|r|r|c}
 &\text{outgoing masks}&H&(c_3,c_5,d_{33})\\\hline
 A&26,16,35,22,4,27&19&(5,4,0)\\
 B&26,16,35,54,4,19&23&(5,4,1)
\end{array}
\]
This is just the reversal of \(5\to3\). It replaces triangle \(253\) by \(035\) and pentagon \(14253\) by \(03542\) (cyclic notation). The new triangle \(035\) is disjoint from the retained \(142\), while the departed one made no disjoint pair. **The entire increment is \(4\) from one new joint packing.** Neither individual cycle tally increased. The first jump can be seen at the level of a sequence of individual odd cycles; the second exposes whether two complete small packets can occupy the same host without overlap. That is a precise micro/macro difference, not a proof that every move across a numerical gap has this route.

## 3. A Chan–Pak construction and a limitation it actually escapes

Another 23-path strong board is \(C=[26,20,33,22,4,27]\), with profile \((6,5,0)\). For the ordered \(j\)-slot counts \(R_j\) of the return-ring theory, coloring each odd cycle and each uncovered vertex yields, at order six,
\[
 R_j=j^6+2c_3j^4+(2c_5+4d_{33})j^2.
\]
Thus \(A\to B\) changes \(R_j\) by \(4j^2\), while the **equal-count** boards \(B,C\) satisfy
\[
        R_j(C)-R_j(B)=2j^2(j^2-1)\equiv0\pmod{24}\quad(j\in\mathbb Z).
\]
The divisibility holds because \(j^2(j^2-1)\) is divisible by 3 and 4. Any finite context whose scalar is an integer polynomial in these ordered-slot entries inherits the congruence; this includes ordinal sums and the unmarked return-ring transforms, using their exact integer coefficients. Such a context cannot separate these two seeds by 2. This is an obstruction for a **specified** type of completion, not a no-go for marked insertions.

**A marked apex beats the obstruction.** Give a new vertex the same outgoing mask 44 in either board, so it beats \(2,3,5\); it both wins and loses to the old board and therefore preserves strong connectivity. The exact counts are \(131,133\). Mask 17 gives \(77,75\) in the same order. These are the only two of the 64 equal marked attachments giving difference 2. The formula for a marked apex partitions the old vertices before/after it: the last endpoint of the first path must beat the apex and the first of the second must lose to it (empty pieces are permitted). That **marked endpoint condition** is not included in \(R_j\). This gives actual adjacent odd strong counts around 132, a prime and a multiple of seven in one calibrated interface. The two seed boards are different, so this is not claimed as a single-edge flip from 131 to 133.

There is also a direct growing family. Ordinally join \(m\) copies of the count-23 boards, with \(a\) copies of \(B\) and \(m-a\) of \(C\), then apply \(\mathcal F_1\) of the return-ring construction. Since \(R_2(B)=272,R_2(C)=296\), the \(m+1\) distinct strong counts at the same order \(6m+2\) are
\[
                   23^m+272^a296^{m-a}\quad (0\le a\le m).
\]
The replay checks primes 81041, 23843719, and 21911431 from the first mixtures. This branch establishes literal marked-versus-unmarked control and explicit primes, not an eventual interval covering all odd targets.

## 4. Absolute comparison: the 7→21 Latin clock has a different integral defect

Use rows 0 and 1 of the cyclic Latin square \(L(r,c)=r+c\pmod m\). Their relative column map is one \(m\)-cycle, with integral transport module \(\mathbb Z[C_m]\). This is a comparison object for a clock of length 7 or 21, not the Chan–Pak count itself.

For prime \(\ell\), jointly evaluating a polynomial at 1 and \(\zeta_\ell\) gives
\[
 \mathbb Z[C_\ell]\hookrightarrow \mathbb Z\oplus\mathbb Z[\zeta_\ell],
 \qquad \operatorname{coker}=\mathbb Z/\ell .
\]
The image is precisely \((u,v)\) with \(v\bmod(1-\zeta_\ell)=u\bmod\ell\). Indeed lift \(v\) to a polynomial and then add a multiple of \(\Phi_\ell\), whose value at 1 is \(\ell\). Over the rationals the sectors split; over the integers one marked congruence glues them.

At 21 write \(C_{21}=C_3\times C_7\) and tensor the two evaluations. The cyclotomic target has four sectors \(1,3,7,21\), and the exact defect is
\[
           (\mathbb Z/3)^7\oplus(\mathbb Z/7)^3
       \quad\text{with Smith factors }1^{14},\,3^4,\,21^3.
\]
In fact the two prime evaluation matrices have Smith diagonals \((1,1,3)\) and \((1,1,1,1,1,1,7)\); their tensor product gives these primary multiplicities immediately. In coordinates \(u_1,u_3,u_7,u_{21}\) the missing marks are the two reductions at \(\zeta_3=1\bmod3\), comparing sectors \(3\to1,21\to7\), and the two at \(\zeta_7=1\bmod7\), comparing \(7\to1,21\to3\). To see sufficiency, localize at 3 and at 7 separately: the other prime's comparison splits there. All other primes already split. The same calculation works over a Dedekind coefficient ring finite and free over \(\mathbb Z\), and after tensoring with an invertible ideal line \(I\); the defect then has components \((I/3I)^7\) and \((I/7I)^3\), using the base-changed cyclotomic lattices.

This is a concrete extension of the [exact two-minor correction](../ternary_parent_signed_cofactor_shtuka_20261209/README.md): even a principal line with unit transitions can acquire torsion if one compares only rational sectors. Locally in characteristic \(\ell\), the actual cyclic \(\ell\)-module has a single Jordan block, while its split lattices give blocks \(1,\ell-1\). The natural repair is to keep the reduction gluing, not to estimate determinant generator size harder. This is finite integral transport in the spirit of [Scholze's comparison framework](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85), not a global shtuka over \(\operatorname{Spec}\mathbb Z\).

## 5. Collatz: the same Latin square does not determine the next lift

Use the shortcut map \(T\) with even branch \(x/2\) and odd branch \((3x+1)/2\). The following three **equal-duration** words are actual legal 11-step programs (bits in time order):
\[
\begin{array}{c|r|r|c}
\text{word}&\text{input mod }2048&\text{least positive landing}&T^{11}(x)\\\hline
00001011010&912&37&(81x+1904)/2048\\
11011011000&507&181&(729x+1085)/2048\\
00000000101&256&2&(9x+1792)/2048 .
\end{array}
\]
Modulo 7 the three maps are \(x,2x,4x\), a literal cyclic Latin square on \(\{1,2,4\}\). Yet writing \(B,C\) for the last two maps in the table,
\[
                 BC(x)-CB(x)=-151333/2048^2
\]
has \(7\)-adic valuation 1. Thus the two orders agree on the Latin chart but not modulo 49. Every finite sequence of rows has positive legal representatives in any starting residue modulo \(7^h\): concatenate the words, take the unique dyadic parity cylinder, and combine it with the odd-modulus start by CRT. For the two orders the representatives are chosen separately; they are not two available scripts on the same starting positive integer. Each program contracts on its positive cylinder. The claim does not imply that arbitrary orbit histories select this chart.

For a contrasting case where the **center really is coherent** take \(G=(9x+11)/64\), the guarded word \(100100\), with center \(1/5\) and slope \(\lambda=9/64\). It has order \(3\cdot7^{\max(0,h-2)}\) modulo \(7^h\): its order mod 7 is 3, and \(9^3-64^3=-49\cdot5\cdot11\cdot97\). Put \(e_h=7^{\max(0,h-2)}\). The rows \(G^{e_h},G^{2e_h},G^{3e_h}\) give compatible Latin addition on \(1/5+(\lambda^{e_h})^j\), \(j=0,1,2\), since the reduced order-three generator is unchanged by taking its seventh power. The inverse row is represented by complementary exponent on this finite chart, **not** by an inverse contracting map on positive integers. These two models distinguish an honest all-depth centered transport from an apparently identical mod-7 Latin table with a hidden order defect at the next level.

The three lanes share a test, not a solution: keep the directed frame, the integral residue gluing, and the marked local observer before treating two rows or two scalar counts as interchangeable.

Replay: node replay.cjs.
