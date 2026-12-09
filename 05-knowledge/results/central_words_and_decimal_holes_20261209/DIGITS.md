# Exact digit placement: an explicit missing-block graph and a two-word theorem

This extends the [998001 workshop and prefix-hole bound](../decimal_998001_proof_transfer_workshop_20261209/README.md), its [conditional carry replay](../decimal_998001_cube_carry_graph_20261209/README.md), the [three-bit Ferrers address](../square15_ferrers_singer_syndrome_20261209/README.md), [aliquot and base-nine clocks](../aliquot20_phase_tomography_20261209/README.md), and the [even/odd paired bucket graph](../metagraph_even_odd_center_buckets_20261209/README.md). Here “cubing digits” means sum of digit cubes, not integer cubing or cubing a denominator. The new result makes placement exact, with a literal pair of alternate suffixes rather than a re-check of a large period.

## 1. Classify every missing ordered pair at the cube level

Let \(B=10^w,\ b=B-1\), and read successive aligned width-\(w\) chunks of \(1/b^{L+1}\). An “\(L\)-block word” is an \(L\)-chunk reading at any aligned state; leading zeros in chunks are retained. The possible remainders are exactly \(r=1+bs,\ 0\le s<b^L\). Indeed for each odd prime \(p\mid b\), \(v_p(B^j-1)=v_p(b)+v_p(j)\) by elementary binomial lifting; the order mod \(b^{L+1}\) is \(b^L\), and all its remainders are \(1\bmod b\). Therefore the list of observed codes is
\[
 c(s)=\left\lfloor\frac{B^L}{b^{L+1}}(1+bs)\right\rfloor .
\]
Put \(\delta=1-(b/B)^L\). The least integer state that can reach \(c\) or later is
\(\lceil(1-\delta)c-1/b\rceil=c-\lfloor\delta c+1/b\rfloor\).
An integer word code \(0\le c<B^L\) is absent exactly when
\[
 \lfloor\delta(c+1)+1/b\rfloor-\lfloor\delta c+1/b\rfloor=1.
\]
This includes the last code: the first state at or beyond \(B^L\) is \(b^L\), the first unavailable state. Missing codes are a finite Beatty list, with spacing either floor or ceiling of \(1/\delta\).

Take \(L=2\), the \(1/(10^w-1)^3\) clock. If \(c=aB+y\) with predecessor \(a\) and suffix \(y\), a code is missing exactly when \(a\bmod B\) has a representative in the interval \((u_y,u_y+2-1/B]\), where
\[
 u_y=(2-1/B)y+B/(B-1)=2y+1+1/(B-1)-y/B .
\]
Hence the **entire** ordered missing graph is
\[
\begin{array}{c|c}
 \text{suffix }y&\text{missing predecessors}\\
 0&2,3\\
 1&4\\
 y\ge2&2y+1,\ 2y+2\pmod B .
\end{array}
\]
This is a doubling-address law with precisely two exceptional ending addresses, not a fitted pattern. Every predecessor misses exactly two suffixes except predecessor 1, which misses one. There are \(2B-1\) missing ordered pairs. If both orders of a *distinct* pair are missing, the congruences solve uniquely up to swap: \(\{(B-4)/3,(2B-5)/3\}\). To see it, for \(a,y\ge2\) solve \(a=2y+e,\ y=2a+f\bmod B,\ e,f\in\{1,2\}\). Equal \(e,f\) give the two loops \(y=B-1,B-2\); unequal ones give the listed pair. Pairs involving 0 or 1 fail directly by the exception rows. This proves the old width-three unordered gap \(\{332,665\}\) simultaneously in every width.

## 2. Two words suffice, and exactly when

For cube scores \(C(y)\), the missing graph cannot omit two distinct words of the same score at the same predecessor. For two ordinary suffixes their missing-predecessor sets intersect exactly when they differ by \(B/2\). Such two words differ only in their first digit by 5, so their cube scores are different. The exceptional overlaps are \(\{0,B/2\},\{0,B/2+1\},\{1,B/2+1\}\), also with different scores. This generalizes unchanged to a sum of any strictly increasing digit weight, not only cubes.

Conversely every individual suffix is missing after at least one predecessor. Thus an exact score is available after **every** predecessor iff there are at least two words of that score, no density or random assumption. Counting the small words gives sharp minimum widths for the six targets:

| score | minimum width | two interchangeable suffixes | obstruction at previous width if a word exists |
|---:|---:|:---|:---|
| 1 | 2 | 01, 10 | predecessor 4 misses 1 |
| 2 | 3 | 011, 101 | predecessor 23 misses 11 |
| 4 | 5 | 11101, 11110 | predecessor 2223 misses 1111 |
| 24 | 4 | 2202, 2220 | predecessor 445 misses 222 |
| 88 | 4 | 2224, 2242 | no width-three word |
| 288 | 3 | 624, 642 | no width-two word |

For all widths \(w\ge10\), **every attainable nonextreme cube score** is universal at the cube level. If any representation has two different digits, interchange their locations. The only candidates still needing attention are constant words \(d^w\). For \(d=1,\ldots,8\), the shortest nonconstant replacement lengths are \(8,7,5,6,5,4,7,10\), respectively. The finite recurrence counts exact words up to two: start \(a_0(0)=1\) and take \(a_{n+1}(s)=\min(2,\sum_{d=0}^9 a_n(s-d^3))\); it checks the lower bounds. Example alternative multisets in that order are \(00000002,0001133,01125,012555,11467,1278,0666889,1229999999\). Pad with the original digit after the minimum length. Scores 0 and \(729w\) really are extreme and unique.

## 3. The same two suffixes survive thousands of prefix blocks

At general \(L\), after any specified prefix of length \(L-1\), the missing condition for a proposed last suffix \(y\) says that a certain phase lies in a half-open arc of length \(\delta\) on the unit circle. For suffixes differing by \(D\), the two arcs are shifted by \(D\delta\). If \(D\delta\ge\delta\) and \(D\delta\le1-\delta\), they are disjoint. This is equivalent to \(\delta\le1/(D+1)\) for positive integer \(D\). It does not presume that the possible prefixes fill the whole circle.

Take any two different digits in a word and put them in the last two positions, then swap them for the alternative word. The score stays fixed and the difference is \(9|a-b|\le81\). Consequently for width \(w\ge10\), every attainable nonextreme score is attainable after **any** specified \(L-1\)-block prefix in the \((B-1)^{L+1}\) clock for \(L\le B/82\) (use \(\delta\le L/B\)). This repairs a weakness of using only the number of missing slots: the alternative pair is deliberately placed far enough apart in phase, even when the raw number of holes grows with \(L\).

At width five, all six scores have such a pair with distance at most 18: shift a 0/1 pair for 1,2,4, a 0/2 pair for 24, a 2/4 pair for 88 or 288. With \(B=100000\), the exact bound from this test is \(19\cdot99999^L\ge18\cdot100000^L\), holding up to **\(L=5406\)**; the replay compares the two integers at 5406 and 5407. Thus all six scores can be chosen separately after any prescribed common prefix of 5405 whole chunks. They need not occur at the same phase. With the existing phase-tomography vocabulary, both words carry the same report but have deliberately separated exclusion phases.

## 4. Decimal, base nine, and aliquot: different operations with two exact bridges

* The literal base-nine strings \(88_9=9^2-1\) and \(288_9=3\cdot9^2-1=3^5-1\) encode a two-place carry. This is distinct from applying base-nine digit cubing to the **integers** 88 and 288. For the six given integers, base-nine digit cubing fixes 1 and routes the other five into the single 11-cycle \(128,134,638,1198,470,476,980,540,432,152,856\). The merges are literal: \(2\to8\to512\to736\) and \(24\to224\to736\); \(4\to64\to344\) and \(88\to344\); \(288\to152\). The shared long cycle contrasts with the different decimal cube destinations.
* Decimal cubes send 1 to itself, 2 to 371, 4 to the cycle \(55,250,133\), 24 and 288 to 153, and 88 to 370. Squaring the digits instead sends the five nonunit seeds to the ordinary eight-cycle through 4. None of these statements uses the unrelated fact that the decimal Armstrong list has 88 positive numbers (that list varies the exponent with the length).
* For any positive decimal integer divisible by 3, digit cubing preserves 0 mod 3 and the only positive attractor in that residue is 153. The finite check needs only positive states through 2916: every number with at least five digits decreases, since \(d9^3<10^{d-1}\) for \(d\ge5\), and a number with at most four digits maps into the stated closed interval. The analogous bound in base nine is 2048. Thus the shared decimal destination of 24 and 288 is forced, not just noticed in two traces.
* Let \(s\) be the proper-divisor sum. \(s(24)=36\) is the exact tail after two cube iterations of 288 (\(288\to1032\to36\)); \(s(288)=531\) is a rearrangement of 153, so its very next cube read is 153. In fact **every** \(n=2^{2u+1}3^v,\ u\ge0,v\ge1\), enters the 153 basin both directly and after one aliquot step: \(n\equiv0\bmod3\) and \(s(n)\equiv(2^{2u+2}-1)\cdot1\equiv0\bmod3\). This is a multiplicative family where the digit and divisor rules provably agree on the destination, although the paths differ. By contrast \(s(88)=92\) goes to 371 while 88 itself goes to 370.

See [the center-word theorem](README.md) for the separate, exact tournament source of 24, 88, and 288. The correspondence with digits is a shared proof principle (retain a parity or phase until it is read), not a claimed bijection between decimal addresses and tournament classes.


## 5. Keep just the missing phase information: squares, one path, and five score rails

View the missing-code matrix \(M\) as bipartite, with predecessor rows and suffix columns, not as an undirected collapse of numeric addresses. Write \(h=B/2\). For each \(2\le y<h\) the two suffixes \(y,y+h\) share two missing predecessors, and form a separate \(K_{2,2}\). The four exceptional suffixes and four exceptional predecessors give exactly the alternating path
\[
 1_{\rm pre},\,h_{\rm suf},\,2_{\rm pre},\,0_{\rm suf},\,3_{\rm pre},\,
 (h+1)_{\rm suf},\,4_{\rm pre},\,1_{\rm suf}.
\]
Thus the repair to a matching of binary buckets is *one path*, not an ad hoc numerical exception. The generic four-cycle corresponds to one unresolved column contrast. The exceptional block is triangular with diagonal ones after ordering as above. It follows that \(M\) has rank \(h+2\) and kernel spanned by \(e_y-e_{y+h}\) for \(2\le y<h\). The allowed matrix \(J-M\) has exactly the same kernel: a solution of \(Mx=\mathbf1\) has total sum \(h\), with one per generic component and two on the exceptional path. If \((J-M)x=0\), write \(s=\sum x_y\); the same computation gives \(s=hs\), hence \(s=0\), and then \(Mx=0\).

Now suppose the suffix masses are unknown and we separately observe their **cube-score histogram**. On each still-unresolved contrast \((y,y+h)\), the score histogram sees the incidence of the edge \(C(y)\longrightarrow C(y+h)\). Different suffix pairs with the same two scores remain distinct parallel edges. The exact remaining invisible space is the circulation space of this score multigraph. A spanning forest gives a minimal combined read: record just the signed mass of each nonforest pair, then subtract its load and peel the remaining forest to recover every pair difference. For unrestricted real masses the cycle rank is a lower bound on the number of additional scalar linear observations, so this repair keeps precisely the information needed. Positive input distributions have the same local lower bound around a strictly positive distribution.

If the leading digit of \(y\) is \(a\in\{0,1,2,3,4\}\), the five possible score jumps are \(125,215,335,485,665\). Every edge lies on one of five congruence rails modulo 5. At widths 1 through 5 the rank contributed by the score-incidence graph is \(3,39,184,611,1404\), leaving respectively \(0,9,314,4387,48594\) independently needed signed reports. So a few discrete score reads can identify a given target yet are very far from identifying an entire distribution. This is the same distinction as in [64-phase selective tomography](../aliquot20_phase_tomography_20261209/SELECTIVE-REPAIR.md), now with an explicitly described error graph.

The score-incidence rank is \(729w+O(1)\) as \(w\to\infty\). Here is a direct central-interval proof. With \(k=w-1\), all scores from \(0\) through \(729k-C\) occur as lower-tail cube totals for some absolute \(C\) and sufficiently large \(k\). Indeed the nonnegative deficit generators \(729-d^3\) include 729, 217 and 386 with gcd 1. Choose a bounded representative and bounded-length decomposition of a deficit in each residue modulo 729. For a target score at least 729 times that length bound and at most \(729k\) minus the representative bound, add enough zero digits (each of deficit 729) to reach its requested deficit, and finish with nines. Scores below the fixed threshold follow by ones. Over this long central score interval both jumps 125 and 215 are available, using \(a=0,1\); start at score 2 to avoid the two exceptional suffix labels. Divide each rail by 5: jumps 25 and 43 connect any 68 consecutive points, since adding 25 modulo 68 either advances 25 or retreats 43, and 25 is coprime to 68. Overlapping such windows connect the whole middle of each rail. There are therefore \(729w-O(1)\) independent incidence columns, with the opposite bound from the number of score values. In this precise linear-observation model the number of extra reports needed is \(B/2-729w+O(1)\); the forest rule gives the exact finite number.


## 6. A literal 1→2→4 shortcut and its return determinant

Use a **directed** graph now, from missing suffix \(y\) to a missing predecessor \(a\), and translate both addresses by one: \(z=y+1,\ z'=a+1\) modulo \(B\). Away from the two exceptional addresses it is precisely the binary address graph \(z\to2z,2z+1\). The exception **removes the two zero-bit steps \(1\to2\) and \(2\to4\), and puts back the shortcut \(1\to4\)**. The other outgoing edges of 1 and 2 are left untouched. Thus the earlier 1–2–4 pattern is literally the missing-address surgery, not a separate Collatz claim. This is the directed counterpart of the \(P_8\) repair of the bipartite graph.

For the unmodified adjacency operator \(A\), a walk of length \(j\) starting at \(u\) ends at \(2^j u+d\) for the integer encoded by its \(j\) binary digits, \(0\le d<2^j\). Consequently
\[
 (A^j)_{uv}=\#\{0\le d<2^j:\ d\equiv v-2^j u\bmod B\},\qquad
 \operatorname{tr}(A^j)=2^j-1+\gcd(B,2^j-1).
\]
For \(B=10^w\) the base determinant is
\[
 \det(I-tA)=(1-2t)\prod_{r=1}^w(1-t^{4\cdot5^{r-1}}).
\]
One proof uses the characters \(\chi_\ell(z)=e^{2\pi i\ell z/B}\): the transfer is \(\chi_\ell\mapsto(1+e^{2\pi i\ell/B})\chi_{2\ell}\). Frequencies not on cycles are transient and give unit determinant factors. On nonzero cycles the weights telescope, using \(1+x=(1-x^2)/(1-x)\), to 1. The cyclic frequency group has odd order \(5^w\); on frequencies of exact conductor \(5^r\), 2 has order \(4\cdot5^{r-1}\), by the literal first return \(2^4-1=15\) and lifting at 5. There is one such cycle for each \(r\). Frequency zero supplies the factor \(1-2t\).

The true missing graph has \( \widetilde A=A+UV^{\mathsf T}\), \(U=(e_1,e_2)\), \(V=(e_4-e_2,-e_4)\), for outgoing-row adjacency. The entire new cycle determinant is the old one times the **two-by-two** factor \(\det(I_2-tV^{\mathsf T}(I-tA)^{-1}U)\). Each entry is explicitly a difference of the walk counts above, through four named addresses. Thus one keeps the global binary rotation and pays only for the actual 1–2–4 surgery in the inverse. This is the same mechanism as the repo's separate [Fermat doubling clock](../fermat_bott_petersen_spinor_gate_20261209/README.md) and [Walsh metagraph resolvent](../metagraph_walsh_sheet_forms_20261208/README.md), now on an actual decimal exclusion graph.
