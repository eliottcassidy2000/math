# Turning the two 1755 exits into an actual unit flip

**FINITE-EXACT.** A common eleventh vertex changes the counts on the marked fork from \((1701,1755,1755)\) to \((15665,15667,15523)\). Thus the same extension singles out the first branch and reduces its one-arc gain from 54 to 2. Two arbitrary common vertices give **458** unit flips on the original upward edges, with both signs on both edges. Nevertheless, adding up to two such vertices and then programming a fixed root for arbitrarily many steps never lands on \(E_{61}-1,E_{61}+1\) on any edge of the marked triangle cube.

The inherited ten-site tournament \(T\), in zero-based outgoing row masks, is
\[
 (894,508,504,944,224,448,392,769,16,374).
\]
Number the cube coordinates by \(a=\{3,7\}, b=\{2,3\}, c=\{2,7\}\), of weights \(1,2,4\). Reversing \(b\) or \(c\) from corner zero gives the two different 1755 classes. These are physically distinct edges and the entire construction keeps the same marked reversal on both extended tournaments. [Original labeled fork and census](../chanpak_63_group_actions_20261129/exit_witnesses.py)

## Which contacts achieve a gain of two?

A contact mask lists precisely the old sites dominated by the new one. Of the 1,024 choices, mask 238 is the unique one giving an absolute gain of two on either upward edge in this labeling. It beats sites \(1,2,3,5,6,7\). The successful edge is \(b\).

For two vertices \(A,B\) fix \(A\to B\), and choose the two masks on the ten old sites independently. Every unordered pair of new vertices has a unique such ordering. Counts below are numbers of ordered mask pairs on this labeled seed.

| Reversed arc | Gain \(+2\) | Gain \(-2\) | Example with identical contact masks |
|---|---:|---:|---|
| \(b\) | 132 | 96 | \((288,288)\) gives \(11115\to11113\) |
| \(c\) | 130 | 100 | \((13,13)\) gives \(157043\to157041\) |

The two examples in the last column exhaust the identical-mask cases. In each, \(A,B\) form a two-site transitive module. Across all 458 cases and all twelve choices of subsequent root, just two root incidences give equal ending and deletion counts on the two sides: both have masks \((238,0)\) and changed arc \(b\). Roots 2 and 3 have respective differences \(-17678\) and \(12306\) in split counts. Here the zero contact makes \(B\) a sink. This explains why preserving the gain when adding one vertex gives so little information about the response to later contacts.

## A single port reverses the sign of a unit flip

**PROVED with finite-exact coefficients.** Take masks \((908,376)\), with \(A\to B\), and reverse the original arc \(c=\{2,7\}\). This gives \(42921\to42923\). Replace site 8 on both sides by a nonempty tournament \(M\) with the same external incidences. Write \(H\) for its full path count and \(P_2\) for its ordered covers by two nonempty paths. The two resulting counts are
\[
                  42921H+23684P_2,\qquad 42923H+23682P_2.
\]
Indeed, site 8 beats only site 4 on either side. Every visit to \(M\) except the final visit requires a distinct exterior successor beaten by \(M\). Thus a spanning path visits \(M\) in at most two runs. Recording the exterior path and the occupied slots yields a linear combination of \(H,P_2\). A singleton gives \((H,P_2)=(1,0)\). Transitive twins give \((1,2)\) and the measured heights \(90289\to90287\), determining both coefficients. The one changed arc remains external to \(M\).

The signed difference is therefore \(2(H-P_2)\). Its absolute value equals two exactly for modules of orders one and two. For order \(n\ge3\), splitting each full path at each of its \(n-1\) links gives \(P_2\ge(n-1)H\) by concatenation. At order three the transitive and cyclic tournaments have \((H,P_2)=(1,6),(3,6)\). At order at least four the inequality gives \(P_2-H\ge2\). Thus doubling site 8 changes a gain of \(+2\) to \(-2\), and increasing the module further cannot retain either unit gain.

## A quadratic interpolation theorem for arbitrary contacts

**PROVED.** Fix a labeled tournament on \(n\) sites, fix all mutual edges between \(j\) new sites, and fix any root on the union. Regard the individual new-to-old orientations as Boolean variables in \(j\) rows. The full path count \(h\), full path count ending at the root \(e\), ordered two-path cover count with its second path starting at the root \(u\) (first path may be empty), and root-deleted path count \(g\) are polynomials of degree at most two **in each row separately**. All their values follow from
\[
 \left(1+n+\binom n2\right)^j
\]
ordinary path-count samples.

For a fixed permutation or fixed cut permutation the test for a valid path or cover is a product of indicators of the used steps. Each new site appears once and is incident with at most two of those steps. Any step between new sites is already fixed. The relevant factors in any one contact row therefore number at most two. Summing gives the claimed separate degree bound. On a Boolean row a quadratic multilinear polynomial is determined by its values at masks of sizes zero, one and two via subset differences. Apply this consecutively in the \(j\) rows. The argument still holds when the root is new. It also holds for any fixed number of paths with prescribed cuts and endpoints. In the present search, \(56^2\) samples determine the rooted statistics at \(2^{20}\) oriented contact pairs per corner and fixed mutual edge.

## An inverse valid for words of every length

Write \(w=(h,e,u,g)\). A fixed-root bit appends a vertex dominated by every earlier vertex, then reverses the root arc when the bit is one. Starting from the least significant bit of \(x\), it updates
\[
        (h,e,u,g)\longmapsto(h+s(u-e),sg,2u-sg,g).
\]
The final height is \(h-e p+u x-gQ(x)\) with \(p=x\bmod2\), for the same integer \(0\le Q(x)\le x\) on all rooted tournaments. For two states \(w,(k,f,t,z)\) set \(D=zu-gt\). Prescribing counts \(E-s,E+s\) for \(s\in\{-1,1\}\) forces
\[
 D x=(z-g)E+z(-s-h+ep)-g(s-k+fp).
\]
An integral nonnegative address of the correct parity still requires evaluation on the actual bits. [Rooted inverse and the flat 25–23 pair](../torsion_24_prime_graphs_20261129/NINES.md)

**PROVED.** Put \(d_u=t-u,d_g=z-g\). When \(d_u,d_u-d_g\) are strictly positive or strictly negative together, the absolute difference in the two final heights is at least
\[
                   x-|k-h|-|f-e|.
\]
Indeed \(d_u x-d_g Q(x)\) lies between the two endpoint products \(d_u x,(d_u-d_g)x\). Both have the same sign and absolute value at least \(x\). The remaining terms give the estimate by the triangle inequality. Therefore the pair cannot give a unit flip if the first target height exceeds \(h+u(2+|k-h|+|f-e|)\). On at most twelve sites all four registers are bounded by \(12!\). For \(u\), concatenate the two paths: the position of the root recovers the cut. Thus \(E=2^{60}(2^{61}-1)\) exceeds the cutoff throughout this search.

**FINITE-EXACT at exponent 61.** The table includes both converse hands, all 12 physical edges of the three-cube, all roots (including new sites), both target orders and both address parities. At depth two it retains both orientations on the two labeled new sites. This duplicates each case under exchange of those labels. The middle column covers failures of sign, divisibility or parity after the slope bound.

| Arbitrary new sites | Slope bound | Integer inverse rejected | Inconsistent singular | Candidate addresses | Compatible singular |
|---:|---:|---:|---:|---:|---:|
| 0 | 904 | 56 | 0 | 0 | 0 |
| 1 | 1,053,112 | 28,128 | 104 | 0 | 0 |
| 2 | 2,372,995,864 | 42,726,334 | 196,904 | 2 | 0 |

The only candidate up to exchanging the two new sites has masks \((832,203)\), with the first site beating the second, root 8, and changed arc \(a\) from corner zero. Its states are \((108319,20945,120323,25079)\) and \((108823,21244,120492,25257)\). The inverse gives
\[
 x=27545330200664261922060680538009.
\]
The actual counts are \(2899048138544470614301208495520207125\) and \(2900755758551707175519641440476657259\). Both exceed \(E+1\). Neither original upward edge even survives integer inversion.

By comparison, the earlier six-site 25–23 pair has equal \((e,u,g)=(2,50,9)\), so *every* common fixed-root word preserves its gain and the inverse reduces to one scalar midpoint equation. Here every apparently compatible singular case is absent. The result leaves unrestricted extensions of the ten-site fork and the scalar 25–23 equation open. [Six-site midpoint equation](../torsion_24_prime_graphs_20261129/NINES.md)

Run from this directory with Python 3 and a C++17 compiler with a 128-bit integer type. The first command interpolates the contact rows, tests the integer inverses, and replays all remaining addresses in Python integers. The final commands list immediate unit contacts. Each unit row gives the two masks, corner, root, both heights, and the differences in \(e,u,g\). Root zero is printed for every unit. Other rows require equal \(e,g\).

~~~sh
python3 -B roots_search.py
c++ -std=c++17 -O3 roots_cube.cpp -o /tmp/roots-cube
/tmp/roots-cube 1 0 0 units
/tmp/roots-cube 2 0 0 units
~~~
