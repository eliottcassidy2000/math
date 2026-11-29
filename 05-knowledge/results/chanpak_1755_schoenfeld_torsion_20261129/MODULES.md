# How the two 1755 classes separate under substitution

Write \(C\) for the ten-site 1701 center and \(U,V\) for its 1755 exits on sites \(\{2,3\}\) and \(\{2,7\}\) respectively. Reversing \(\{3,7\}\) on \(U\) gives the 1757 corner \(W\). The eight corners share their labels. Throughout, a module is a vertex set on which every exterior vertex has uniform incidence. A substitution at a single site replaces it by a nonempty module. [The marked cube and outgoing rows](ROOTS.md)

## What every exterior sees

**PROVED with finite-exact coefficients.** Put \(F_r(T)\) equal to the number of ordered spanning covers by \(r\) nonempty directed paths. In a common uniform exterior the height of a tournament with module \(T\) is \(\sum_r w_r F_r(T)\). Here \(w_r\) counts quotient words with exactly \(r\) visits to its site. The disjoint excursions between visits are freely permutable, so \((r-1)!\mid w_r\). The triangular excursion probes give the exact gcd across *all* exteriors by taking the gcd of the coordinates \((r-1)!F_r\). The same integer triangular change of basis applies to signed differences. [THM-3121, path-cover walk substitution](../../../01-canon/theorems/THM-3121-path-cover-walk-content-substitution-kernel.md) · [Exact module ideal and triangular probes](../session293_cycle_returns_20261113/control/MODULE_IDEAL.md)

| Objects compared | Signed changes in ordered covers, starting with one path and dropping trailing zeros | Gcd of all common exterior changes |
|---|---|---:|
| \(C\to U\) | 54, 1044, 5688, 13392, 14400, 5760 | 18 |
| \(C\to V\) | 54, 3564, 42768, 217152, 565200, 790560, 564480, 161280 | 54 |
| \(U\to V\) | 0, 2520, 37080, 203760, 550800, 784800, 564480, 161280 | 360 |
| \(U\to W\) | 2, 2140, 33768, 194352, 540000, 780480, 564480, 161280 | 2 |

The ideals for individual \(C,U,V\) have generators \(9,45,45\), respectively. Thus a uniformly attached exterior cannot shrink either gain 54 to two. Both 1755 modules give only multiples of 45 in every exterior. Since \(E_{61}\equiv1\pmod{45}\), an upper endpoint containing either one as a module is impossible.

There is also an exact geometric distinction. For every quotient, replacing \(U\) by \(V\) weakly increases the height. Equality holds precisely when the marked quotient site is a singleton strong component. Otherwise the increase is at least **2520**, attained by the three-site cyclic quotient. Indeed a site in a nonsingleton strong component lies on a directed triangle \(sxy s\). Insert each missing quotient vertex into this word by the ordinary path insertion rule, taking a boundary position if needed. All comparisons with either copy of \(s\) agree. This leaves two distinct visits, so \(w_2\ge1\). Conversely any return supplies a directed closed walk through the site and hence a nonsingleton strong component. For the three-site cyclic quotient \(w_2=1\) and higher coefficients vanish. This gives two exact exterior heights \(3\cdot1755+47610=52875\) and \(3\cdot1755+50130=55395\). The comparison changes the whole block between two different classes.

For the physical edge \(U\to W\), a common exterior preserves the gain two precisely when the quotient is transitive. Indeed its one-visit coefficient is the quotient's Hamilton count, which is at least three for an intransitive tournament by the odd-cycle formula. A transitive quotient gives exactly one visit and a unique ordering. In particular this extension cannot move the midpoint at fixed gain. [Grinberg and Stanley, Rédei–Berge symmetric function](https://arxiv.org/abs/2307.05569)

## Arbitrary tournaments substituted at a single old site

**PROVED with finite-exact quotient coefficients.** For any of the 12 marked edges of the original cube, choose any of the eight sites outside the flipped arc and substitute any tournament \(T\) on \(n\) vertices there, identically on both sides. If the resulting heights differ by two then \(n\le19\), and the total order is at most 28. In particular no such substitution can cross \(E_{61}\), since \(28!<E_{61}-1\). This allows every tournament at the substituted site.

Here is a general order bound for a prescribed small difference. Write \(d_r\) for the differences between the two exterior quotient-word counts. For a permutation of \(T\), call an adjacency a descent if its tournament arc points backwards. If \(D_j(T)\) counts permutations with \(j\) descents, cutting at all descents and then at further adjacencies gives
\[
 F_r(T)=\sum_{j=0}^{r-1}\binom{n-1-j}{r-1-j}D_j(T).
\]
Thus the signed gain is \(\sum_j B_j(n)D_j(T)\), with
\[
 B_j(n)=\sum_{r=j+1}^{s}d_r\binom{n-1-j}{r-1-j},
\]
where \(s\) is the maximum number of visits, and impossible binomials vanish. At \(n\ge s\), Pascal's identity gives \(B_j(n+1)=\sum_{i\ge j}B_i(n)\). Once all entries have the same weak sign and \(|B_0(n)|>2\), that inequality persists for every larger order. Since \(D_0=H(T)\ge1\), every receiver has absolute gain greater than two from then on. More generally, any nonconstant profile difference (some \(d_s\ne0\) for \(s\ge2\), chosen maximal) eventually has this property for any fixed gain bound. Each nonzero \(B_j\) has leading sign that of \(d_s\), and \(B_0\) grows like \(d_s n^{s-1}/(s-1)!\). This proves an all-order obstruction to bounded gains in a fixed one-site chart.

For our 96 charts, at most five visits occur, since two distinct outside sites separate each successive pair. Subset recursion over unused singleton sites and remaining visits gives the coefficients. At order 20 all 96 rows satisfy the persistent sign test. Below 20 it leaves 69 chart/order pairs as necessary candidates, with the sole order-19 case on cube edge \(4\leftrightarrow5\) at site 5. Sharpness of 19 for actual receivers is open. [Exact coefficients and sign checks](fork_modules.py)

## Two simultaneous transitive substitutions

**FINITE-EXACT with unbounded input block sizes.** Work in the four corners of the earlier 25–23 square, the eight original ten-site corners, or their eight common extensions by the apex of mask 238. At *any* two distinct sites insert transitive blocks of positive sizes \(m,n\), leaving all other vertices as singletons. Across all three universes neither endpoint \(E_{61}-1\) nor \(E_{61}+1\) occurs even individually. Keeping both sites away from a fixed marked flip includes 24 square, 336 original cube and 432 extended cube edge/site choices.

Between consecutive outside singleton sites, including the exterior gaps, the quotient word contains an empty sequence, one of the two block sites, or both in the unique forward order. Dynamic programming appends those gap words and one unused singleton at a time, giving integer counts \(c_{ij}\) for \(i,j\) visits. In a transitive block the ordered covers are precisely the surjections \(L(m,i)=i!{m\brace i}\). The height is therefore \(\sum c_{ij}L(m,i)L(n,j)\). Every computed quotient has positive \(c_{21},c_{12}\). Because \(L(m,2)=2^m-2\) and \(L(n,1)=1\), any size at least 121 already overshoots \(E_{61}+1\). The width rectangle \([1,120]^2\) is exhaustive.

There are 345,600 square, 4,838,400 original cube and 6,220,800 extended cube *paired* width tests. In the individual-height search, reduction modulo \(2^{64}\) leaves 59 labeled lower candidates on the original cube, together with 34 lower and 119 upper candidates on the square. All are rejected by exact positive evaluation clipped at \(E_{61}+2\). The square has 29 actual paired *residue* matches. These give a direct example of an apparent two-sided match disappearing at integer precision. Its unique two-site profile with constant signed gain on all positive transitive widths uses the two twins 3 and 5 on the doubling edge. They merge into one transitive block, so only the sum of their widths matters. The checker tests equality of the nonconstant cover coefficients. Necessity follows because the functions \(r!{m\brace r}\) are linearly independent in \(m\), by their triangular evaluations at positive integers. [Two-port search](two_ports.cpp)

Run these commands from this directory.

~~~sh
python3 -B fork_modules.py
c++ -std=c++17 -O3 two_ports.cpp -o /tmp/chan-two-ports
/tmp/chan-two-ports
~~~
