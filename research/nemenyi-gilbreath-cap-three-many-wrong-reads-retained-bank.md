# Optimal cap-three survival banks with several wrong physical reports

Extend [Shannon's one-wrong-report bank](https://github.com/eliottcassidy2000/math/blob/9dc4282355bae20321d38f4490eb52a6f85af36a/research/shannon-gilbreath-cap-three-one-wrong-physical-read.md). In the dyadic cap-three spike model, a charge impulse has complemented label $C\subseteq[h]$ and physical read at $S$ is the bit $1[S\subseteq C]$. Distinct selected impulses must be identified to survive; the separate no-charge gate tape survives under every selected impulse answer.

Fix $e\ge1$ possible adversarial wrong reports, no rereads, put $D=2e+1$ and $d=\lceil\log_2(D+1)\rceil$. Assume $h\ge2d$.

**The largest robustly retainable impulse bank has size**
\[
 1+\sum_{j=d}^{h}\binom hj .
\]
Every maximizing bank contains all labels of size at least $d$ and exactly one smaller label, whose size $c$ satisfies $2^d-2^c\ge D$. In particular the empty label always works. Add one more tape for the separate no-charge tape. For example with two wrong reports ($D=5,d=3$), keep every label of size at least three and choose either the empty label or any one singleton. With three wrong reports ($D=7,d=3$), only the empty small label works.

## Pair interference and the upper-shadow charge

The full physical-word distance is
\[
 {\rm dist}(C,C')=2^{|C|}+2^{|C'|}-2^{1+|C\cap C'|}.
\]
A robust bank requires minimum distance at least $D$, even for adaptive queries, since otherwise a common corrupted full transcript answers any sequence of distinct questions. Conversely full-word minimum-distance decoding gives robust survival on such a bank. Distinct labels of size at least $d$ are mutually separated by at least $2^d$ (use their possible size equality or strict size inequality in this formula). For a smaller label of size $c$, its closest label of size at least $d$ occurs at a containing $d$-set and has distance $2^d-2^c$. This proves the construction and its stated compatibility.

For the upper bound, two labels of size at most $d-2$ cannot both occur, since their distance is at most $2^{d-1}-2<D$. Because $D$ is odd and $2^{d-1}<D+1$, in fact $2^{d-1}<D$. A selected $(d-1)$-set therefore excludes every $d$-set containing it: the distance to such an extension is exactly $2^{d-1}$. If there are $r>0$ selected $(d-1)$-sets, their upper shadow has at least $(h-d+1)r/d>r$ members, by counting extensions and predecessors. This strict loss exceeds the number of added $(d-1)$-sets, leaving at most one additional smaller label anyway. Hence no maximizing bank can use any $(d-1)$-set, and the stated description follows. The argument prices a whole shadow once rather than charging each pair independently.

## Exact fixed read budget at the end of each error band

When $e=2^{d-1}-1$, so $D=2^d-1$, the maximizing bank is unique, with small label empty. Its exact fixed-query cost is
\[
 \sum_{j=1}^d\binom hj .
\]
Against a $d$-set, the empty label differs on exactly its $2^d-1$ nonempty subqueries. Every such position is needed, across all $d$-sets, and these are precisely the nonempty queries of sizes at most $d$.

Conversely those queries suffice. Empty versus any larger label is certified by the subqueries of a $d$-subset. Two distinct labels of size exactly $d$ each have a distinguishing element, yielding at least $2^{d-1}$ nonempty subqueries on each side. Finally, if the larger of two different labels has size at least $d+1$, choose a distinguishing element on that side and $d$ other elements of the same label. The queries which contain the distinguishing element and a proper subset of the $d$ other elements give $2^d-1$ different positions of size at most $d$. All are one for that label and zero for the other. This proves distance $D$ in the fixed bank.

For $d=2$ this recovers the quadratic one-error fixed budget despite [the linear adaptive budget](https://github.com/eliottcassidy2000/math/blob/80ad49c4a56247c268230f1bba59f40f75e40906/research/nemenyi-gilbreath-exact-adaptive-one-wrong-read.md). For $d=3$, correcting three wrong reports on the maximum bank needs exactly all singleton, pair, and triple reads in a fixed bank. No adaptive optimum for general $e$ is asserted. This is a certified lane model, not a statement about the primes.

## Three lies already force a quadratic adaptive budget

For $e=3$ the unique optimum bank consists of the empty label and all labels of size at least three. Its adaptive worst-case budget is $\Theta(h^2)$, in contrast with one lie's linear budget and the exact cubic fixed bank.

**Lower bound.** Follow the truthful empty-label transcript. For each triple $C$ the strategy needs to query at least four of its seven positive positions; otherwise $C$ could fake this transcript with three lies. At most three of these positions are singleton queries, so every triple must contain a queried pair or itself be queried. The graph of unqueried pairs therefore has every triangle paid for by a triple query. Deleting one edge per triangle makes it triangle-free, so Mantel's bound gives
\[
 \#\text{pair queries}+\#\text{triple queries}
 \ \ge\ \binom h2-\lfloor h^2/4\rfloor .
\]
This bound applies to that one transcript, so it does not assume fixed queries.

**Upper bound.** First read all singleton labels, let $A$ be the reported positives, and never reread a physical position. If $|A|\ge6$, take six of its labels and read the rest of the complete subset-query bank on those six coordinates. The true restriction contains at least three vertices because there are at most three false singleton positives. The full-word distance among size-at-least-three restrictions is at least eight, so three lies can be corrected. Keep any three confirmed anchors. For every other vertex, its membership is tested by adjoining it to each subset of the anchors; these are eight distinct reads per vertex (including its already read singleton). A majority identifies its membership even with all three lies. This branch costs $O(h)$.

If $|A|\le5$, the true label has size at most eight. Read all pair queries and let $B$ be the union of the vertices in reported positive singleton and pair queries. Thus $|B|\le14$ (only three false positives can add any other marks). If a true mark is absent from $B$, then its singleton and every pair with another true mark were false negatives. There are at least three such reads, so the true label has exactly three marks and all the lies were spent on that one hidden mark. The other two form $B$, and the complete positive transcript so far consists precisely of their two singleton positions and their pair. In this exceptional transcript the only candidate wholly inside $B$ is empty, and it too has spent all three lies. Scan triple queries consisting of both marks of $B$ and one outsider: every answer is truthful and the positive, if any, names the hidden mark. Outside this special transcript no true mark is outside $B$. Read all remaining subsets of $B$ and use full-word distance there to decode; the cost is an absolute constant beyond the pair queries. Hence $O(h^2)$ queries suffice with no rereads.
