# The unrestricted counts of the 141-site exact rooted crossing

**FINITE-EXACT.** Use the 135-site spine and the four-site marked tail returned by [rooted_crossing.py](rooted_crossing.py) at \(E_{61}-1\). The two additional vertices are the root \(x\) and the common contact \(v\). On the first tournament the ordinary directed Hamiltonian path count is
\[
95991767033817259567135891243504067754095304136540592137547.
\]
After the one-arc reversal it becomes
\[
83235257886758336741868659356260166610586550796739964344753.
\]
The signed change is \(-12756509147058922825267231887243901143508753339800627792794\). On precisely these same labeled tournaments, the number of Hamilton paths beginning at \(x\) and the number of Hamilton cycles up to rotation each increase from \(E_{61}-1\) to \(E_{61}+1\).

For every \(n\)-site tournament each of the \(n\) cuts in a Hamilton cycle is a distinct ordinary spanning path, and the closing edge reconstructs the cycle. Therefore \(H\ge n C\), where \(C\) counts directed spanning cycles up to rotation. In particular even another contact mask producing \(C=E_{61}-1\) at this order cannot attain \(H=E_{61}-1\).

## Positive two-path transfer

Let \(B\) be the spine with its marked tail. Every vertex of \(B\) beats \(x\); the only outgoing edge from \(x\) is to \(v\). The set of sites of \(B\) beaten by \(v\) is \(M\). For \(R\subseteq B\), write \(S_M(R)\) for the spanning paths of \(R\) starting in \(M\). Write \(D(B-R)\) for the spanning paths of the complement ending outside \(M\), with \(D(\varnothing)=H(\varnothing)=1\). Then the ordinary full count is
\[
 H(B)+\sum_{\varnothing\ne R\subseteq B}
 S_M(R)\bigl[H(B-R)+D(B-R)\bigr].
\]

Indeed a spanning path splits at \(v\) into two paths in \(B\cup\{x\}\), the one before \(v\) and the one after it. The sink \(x\) in that induced graph ends whichever of the two paths contains it. If it lies on the left, the left path consists of any path on \(B-R\) followed by \(x\). Its last edge into \(v\) is valid. The right path is either empty (giving \(H(B)\)) or starts in \(M\). If \(x\) lies on the right, then the right path has a nonempty initial part on \(R\) starting in \(M\), followed by \(x\), since \(v\) loses to \(x\). The left path is empty or ends outside \(M\).

Color \(R\) red and the complement blue. In either color the monochromatic spine runs separated by at least one site of the opposite color form an ordered join. Each plain run is an interval whose backward edges are exactly consecutive descents. Every spanning path on such an interval is an ordered sequence of descending contiguous segments, placed in increasing order of their vertex intervals. No two adjacent segments have length one. For a descent between two segments would merge them, and an ascent between disjoint intervals requires the latter to be the higher interval. When the segments meet in the integer order, the connecting forward jump must span at least two sites. This proves the composition description in both directions. The first part size locates the start of the path, and the last part size locates its end. Thus a scalar composition recursion computes the total, start-restricted and end-restricted path counts for any plain interval. Requiring its last vertex to be its highest site adds the condition that the last part has size one.

Only the final run in the color of the last spine vertex can interact against the usual direction with the four tail sites. For a given subset \(U\) of tail sites in that color, its terminal block consists of a plain final run of length \(k\) followed by \(U\), with the possible reversed edge \(a\to p\) from the marked tail site to the last spine site. If it is present, first count paths that concatenate a run path with a tail path, subtracting the boundary ending at \(p\) and starting at \(a\). Each path using the reversed edge instead has exactly four parts:

1. A path on the first \(k-j\) sites of the run, possibly empty.
2. A path on \(U_1\subseteq U\) ending at \(a\).
3. The descending segment of length \(j\ge1\) beginning at \(p\).
4. A path on \(U\setminus U_1\), possibly empty.

Starting at the highest spine site forces all subsequent spine moves to descend consecutively until returning to the tail or ending. No other tail-to-spine edge can be used. Conversely every such choice concatenates legally. This gives exact terminal-block totals with a restriction at either end.

The transfer over alternating monochromatic runs records the last color, presence of a previous red run, and two counts. Their blue factors are unrestricted and end-restricted respectively. Their red factor already constrains the first red run to start in \(M\). Appending another blue run replaces the end restriction on the earlier blue run by the restriction on the new last run. At the final spine run one distributes the four tail sites between the colors using the terminal-block formula. This sums the displayed identity over every coloring exactly once, with only polynomial work in the spine length. The first and last parts of one color can be separated by arbitrarily many runs of the other color.

Run `python3 -B unroot.py` from this directory. Its small-order checks use direct subset counts of ordinary paths before evaluating the large instance. [Exact transfer and checks](unroot.py)

## The unit gain disappears after prefix length seven

**PROVED with finite-exact seeds.** Allow every prefix length \(l\ge0\), every comparison of the apex with the spine and its four tail sites, and flip the apex comparison with the distinguished tail site \(s=l+2\). Orient the initial switch so \(s\notin M\). There are exactly **eight** masks giving an ordinary Hamiltonian path gain of magnitude two. In order of increasing prefix length the triples (length, mask in decimal, first ordinary height) are
\[
 (1,23,109),\ (2,15,275),\ (2,37,217),\ (2,43,317), (3,85,647),\ (4,180,851),\ (5,292,1779),\ (7,392,7477).
\]
Lengths four and five give signed gain \(-2\); the others give \(+2\). Thus **7,477 to 7,479** is the last ordinary unit crossing in this family. This exhausts every apex mask, including those that give different rooted counts from the published selector.

### A positive coefficient rules out the early sites

Write \(m_i=1_{i\in M}\). Expanding the positive two-path formula above expresses the height as a constant, linear terms, and terms \(b_{ij}m_i(1-m_j)\), where \(b_{ij}\) counts all bipartitions into a nonempty red path starting at \(i\) and a nonempty blue path ending at \(j\). Empty blue contributes only a linear term. Hence at \(m_s=0\) the signed gain of changing \(m_s\) to one is
\[
 \Delta_l(M)=d_l-\sum_{i\in M}(b_{is}+b_{si}),\qquad d_l=\Delta_l(\varnothing).
\]
All weights are nonnegative.

Let \(h_k=H(A_k)\), \(e_k\) the number of paths of \(A_k\) ending at its highest site, and \(J_k=\sum_{r<k}h_r\), with \((h_0,e_0,J_0)=(1,0,0)\). A larger spine prefix before any fixed suffix has every edge pointing into the suffix except one returning edge from its first site \(a\) to the highest prefix site. This also holds for the whole enlarged tournament as suffix whenever the added prefix sites all beat the apex. The terminal-block proof yields for any such suffix \(U\)
\[
 H(A_k\text{ followed by }U)=h_k H(U)-e_k S_a(U)+J_k D_a(U)
\]
where \(S_a\) counts starts at \(a\), and \(D_a(U)=\sum_{a\in U_1\subseteq U} E_a(U_1)H(U-U_1)\). For a single-return path the final descending prefix segment can have any length \(j=1,\ldots,k\), and summing the remaining initial path gives \(J_k\). With empty prefix the formula gives \(H(U)\).

All three sequences \(h_k,e_k,J_k\) satisfy pure tribonacci with initial triples \((1,1,1),(0,1,0),(0,1,2)\). Indeed the generating series of compositions with no adjacent singleton parts, including the empty composition, is \(H(z)=(1-z^2)/(1-z-z^2-z^3)\): compositions ending in a singleton have series \(L=z(H-L)\), and compositions ending in a longer part have series \(z^2H/(1-z)\). The series for \(e,J\) are \(L\) and \(zH/(1-z)\). It follows that any fixed-suffix height, and any difference of them, is determined for all additional prefix lengths by its evaluations at zero, one and two. In particular \(d_l\) satisfies pure tribonacci.

Let \(c_k\) be the sum of products of run counts over compositions of \(k\), with \(c_0=1\). It is the total over two-colored run words of length \(k>0\) with first color fixed, since the run colors alternate. Its series is \(1/(2-H(z))\). Hence \(c_{k+3}=2c_{k+2}+c_{k+1}+2c_k\) for \(k\ge1\). For any spine vertex \(i\), set \(t=l-i\). The blue path can take the initial \(i\) spine sites in any order allowed by \(A_i\). Require \(i\) red and its successor blue if present. The remaining suffix of length \(t-1\) starts blue and may have either color at every later site, giving products of run counts. Put all four tail sites in blue, in the order \(0,1,3,2\) of their local labels. Its first site receives an arc from every spine site, and its last site is \(s\). This constructs distinct pairs counted by \(b_{is}\). Consequently
\[
                    b_{is}+b_{si}\ge h_i c_{t-1}.
\]

For \(G(i,t)=h_i c_{t-1}-d_{i+t}\), the exact seed inequalities \(G(i,t)>2\) hold at \(i=0,1,2\), \(t=17,18,19\), and at \(i=3,4,5\), \(t=16\). For each fixed \(t\) this difference is tribonacci in \(i\). For fixed \(i\), its next value in \(t\) is at least the sum of the preceding three in the indicated range, since \(h_i>0\) and \(c\) grows with the larger positive recurrence coefficients. These seeds prove \(G(i,t)>2\) for every \(t\ge17\), \(i\ge0\), and for \(t=16\), \(i\ge3\). If \(l\ge19\), selecting any site earlier than the last fifteen therefore forces the gain below \(-2\).

### The residual finite classification

For \(l\ge19\) there are just 18 free coordinates: the last fifteen spine sites and the three unswitched tail sites. Keep any such mask fixed relative to the suffix. Its gain as a function of the number of earlier unmarked sites is tribonacci by the one-return identity. The script evaluates all 262,144 gain triples at lengths 19, 20 and 21 using the affine weight formula. In exactly 53 triples all three values exceed two, and in the other 262,091 all three are below minus two. These strict same-sign inequalities propagate through the recurrence for all greater lengths. For \(l\le18\) the same positive weight bound and two half-subset sums enumerate all remaining possibilities directly. Evaluating their ordinary heights gives the eight witnesses above.

There is also a short independent envelope for the perfect midpoint. The all-incoming apex has height \(H(B)\), a lower bound by positivity. A universal upper bound is \(2W_B(2)-H(B)\), with \(W_B(2)=\sum_{R\subseteq B}H(R)H(B-R)\). For \(l>0\), color the spine by the two paths. Its last monochromatic run has length \(k\) and a choice of two colors. The preceding spine ends in the opposite color when nonempty, contributing \(c_{l-k}\). Distribute a tail subset \(U\) into the last run color. Then
\[
 W_B(2)=2\sum_{k=1}^l c_{l-k}\sum_{U\subseteq\mathrm{tail}} H(A_k\text{ followed by }U)H(\mathrm{tail}-U).
\]
For \(a\notin U\) the first factor is simply \(h_kH(U)\). Direct evaluation gives possible lengths 82 through 134 for the two prescribed heights. The lower bound is nondecreasing since deleting the first spine vertex reduces one length to the previous one, and a path in a tournament can always insert the missing vertex. Thus the exact rooted witness at \(l=135\) already exceeds the ordinary target throughout its entire mask space. Run `python3 -B unroot_screen.py` to reproduce the inequalities, counts, and envelope. [All-length replay](unroot_screen.py)
