# One marked child at 51, and a least-address inequality for a growth word

## Projective repair

Here the projective point–line incidence and the names from the [original field seed](../berggren_sixth_moore_deletions_20261202/PROJECTIVE.md) are fixed. The root is \(L\), the parent is \(B_0=M_{0,0}\), and the child is \(C=M_{0,1}\) in \(\mathrm{PG}(3,7)\). The forty eligible nonzero slopes are \(\mathbb F_{49}^\times\setminus U\), \(U=\{a:N(a)=1\}\). The affine target multiset has two zeros and one of each eligible slope. The [previous upper bound](../berggren_sixth_moore_deletions_20261202/PACKING.md) is 52 at \(C\) with all fifty prescribed stars retained.

The certificate in **audit.js** gives a spread through \(B_0,C\) omitting \(L\) and every other center \(B_a\). It has eight boundary lines and forty additional affine lines. Six eligible bins are absent (indices 12,14,25,31,35,44), and six eligible bins are doubled (17,22,26,30,34,39), in index \(7\operatorname{Re}(a)+\operatorname{Im}(a)\) over \(\mathbb F_7[i]\), \(i^2=-1\). This spread is obtainable by three regulus reversals from a regular spread; the directly replayable final coordinates do not require the search or regularity.

1. Leave out one extra line from every doubled bin. Add edges from \(C\) to the remaining 42 lines. **\(C\) has degree 51 and all 50 original stars are unchanged.** Thus the frozen optimum is 51 or 52.
2. Keep the entire spread instead. Delete the six original parent edges corresponding to six surplus lines, and add the 48 new \(C\)-edges. **\(C\) has degree 57 with only six original stars edited**, but reaches only 980 distinct vertices in radius two. The six omitted centers are not reached. The minimum for this degree-only problem is at least one by the prior frozen exclusion and at most six by this construction.
3. Reassign six surplus affine lines to the six absent centers, one each. With the two-dimensional field indices used in the audit, line IDs \(867,1101,1302,1498,1692,1940\) are assigned to \(12,14,25,31,35,44\), respectively; \(M_{a,b}\) has ID \(49a+b\). In each recipient bin remove the eight old parent edges to lines meeting the incoming line. The norm check verifies that the receiver itself is skew to the incoming line. All 49 centers are now reached by \(C\) within two steps, with the exact common-neighbor constraint, using **12 edited old stars**. The donors have degree 56 and receivers 50. The full radius-two size is 986, not 3250. This is not a completion with all centers saturated.

All three certificates are checked on the entire 3250-vertex graph, by enumerating actual neighbors and two-step walks from every vertex: no duplicate routes or adjacent two-step endpoints, and maximum degree 57. The three total edge counts are 25,243, 25,243 and 25,201 respectively. The known full-size target is 92,625.

### What the fourfold cover does and does not round to

The [earlier weighted cover](../berggren_sixth_moore_deletions_20261202/PROJECTIVE.md#A-symmetric-fourfold-cover-exists) has 192 copies of 160 distinct lines. Replaying its actual support, the largest conflict-free selection has exactly **36** lines: vertices are the supported lines, and compatibility means disjoint point footprints and distinct bins where affine. A maximum-clique computation branches backwards through a greedy coloring and uses the color number as an upper bound; the independent replay uses 85,550 nodes. Even the best direct rounding of this support reaches degree 45. The improvement to 51 therefore needs lines outside that support. In particular the fractional solution cannot by itself establish an integral 52 or a minimum edit count.

### Lower bound when the actual transport to old centers is required

Keep \(L,B_0\) fixed and insist that a degree-57 child reaches all old centers by exact common-neighbor transport. Any such child's spread has 42 affine members and eight boundary lines: a spread has exactly eight lines meeting but not equal to \(L\), one at each point of \(L\). For every slope compare its multiplicity with the target multiset. A negative discrepancy is necessarily \(-1\), since \(B_0\) is frozen. Every nonzero discrepancy must occur at an edited center: an excess makes an extra common neighbor or short cycle, and a deficit at a frozen skew center leaves no common neighbor.

The first six slope moments (orders 0 through 5) agree with those of the target. Indeed in the coordinates \(w=x/\bar x\in U\), affine members contribute \((aw+b)^k\); the complementary affine \(\mathbb F_7\)-line and the whole field both have vanishing moments for \(1\le k\le5\). A polynomial of degree at most five vanishing at eight points has zero leading coefficient. If there are at most six distinct discrepant slopes, the Vandermonde matrix on them is invertible over \(\mathbb F_{49}\), forcing each discrepancy to be a multiple of seven. A nonzero discrepancy profile always has a deficit, contradicting \(-1\). The zero-discrepancy profile is excluded by the [older exhaustive free-intercept test](../berggren_sixth_moore_deletions_20261202/PACKING.md). Therefore **at least seven stars must change** in this fixed-root, fixed-parent transport problem, not necessarily in the degree-only problem.

At support exactly seven, Newton identities rule out at most five removed slopes: the positive and negative multisets of size at most five have equal moments and would have to coincide. Thus six distinct slopes are missing and one slope \(v\) is increased by six. Their shifted power sums about \(v\) vanish through degree five, so the shifted missing-root polynomial is \(T^6-\lambda^6\) for some \(\lambda\ne 0\). The six missing slopes are exactly \(v+\lambda\mathbb F_7^\times\). The degree-six boundary identity becomes \(\sum_{w\in U}w\pi(w)=\lambda^6\); comparison of the next coefficient of the affine product gives \(\sum_{w\in U} wE_w=-v\lambda^6\), with \(\pi,E_w\) as in the [old moment notation](../berggren_sixth_moore_deletions_20261202/MOMENTS.md). For the latter, the target slope polynomial is multiplied by \((T-v)^6/((T-v)^6-\lambda^6)\); its first altered coefficients are \(\lambda^6\) and \(-v\lambda^6\).

If one also wants every reopened center saturated while retaining the original root, there is a separate joint test. The reopened centers can only use graphs from reopened bins, as a child of a frozen center cannot have a second center parent. With at most eight reopened bins, each saturated center's 49 affine lines sum to zero in slope moments 0 through 7: at each of the eight slices their normalized values fill the field. Another Vandermonde system implies each entry of the cross-bin transfer table is a multiple of seven (include the center itself in its diagonal count). The scaled table has row and column sums seven if every child retains a parent. A candidate for a seven-bin line \(a=v+\lambda t,\ t\in\mathbb F_7\), is to assign graph \((a,b)\) to parent parameter \(s=t+\ell(b)\) for a nonzero \(\mathbb F_7\)-linear functional \(\ell:K\to\mathbb F_7\). This partitions the seven bins into seven complete spreads with \(L\) if \(1\notin\ell(\lambda U)\): at each slice the map \(b\mapsto b-\lambda w\ell(b)\) is invertible. It still needs the distinct recipient tests from the child and joint girth between the changed centers.

### Why the remaining one-line gap is different

A 52 witness would have 45 lines in its closed line star. It must be maximal as a projective partial spread: extending it one line and then completing would recover the forbidden original slope multiset by the earlier blocking-set and Newton argument. Its 40 holes have the known [Blokhuis–Brouwer–Wilbrink geometry](https://d-nb.info/1207625930/34#page=8), not arbitrary unused points. A line containing \(h\) holes belongs to exactly \(h\) planes with 12 holes: count the 40 holes once off the line and eight times on it, using the two possible plane-section sizes 5 and 12. All 12-hole planes have the dual affine blocking-set type, so nonempty lines meet the hole set in 1, 2 or 4 points only. Applying this to \(L\), the boundary count \(m=8-h\) must be 4, 6, 7 or 8.

In addition, fix \(m\) occupied boundary directions. The missing allowable slopes have cardinality \(r=m-3\le5\). For a slice with a boundary line, the 49 normalized values have exactly \(r\) holes \(H_w\). Thus for each \(1\le k\le5\) the moment \(\sum_{h\in H_w} h^k\) must be the evaluation of a degree-\(k\) polynomial in \(w\), with leading coefficient \(\sum_{a\ {\rm missing}} a^k\). The field sum and the boundary line's moment both vanish. For \(1\le k\le r\), subtracting the prescribed leading term leaves degree at most \(k-1\). If all eight boundary directions occur, this gives \(7+6+5+4+3=25\) independent linear consistency equations on the hole-moment data, one code constraint per excess evaluation in each degree. This is a filter on the classified hole sets, not a proof they all fail.

## A growth word and its least positive address

Use the signed shortcut \(T_-(x)=x/2\) for even \(x\), \((3x-1)/2\) for odd \(x\). A word \(w\) of length \(l\) with \(s\) odd steps acts by \((3^s x-C_w)/2^l=g_w x-b_w\) on its actual parity cylinder. The residue modulo \(2^l\) is unique: extensions of a prefix at depth \(i\) are distinguished by adding \(2^i\), which at time \(i\) adds an odd number. This is the finite version of [Bernstein–Lagarias's parity conjugacy](https://websites.umich.edu/~lagarias/doc/bernstein.pdf), with the sign reflected.

For every prefix \(i\) where strict growth above the initial height is required, an integer start satisfies \(x\ge (b_i+1)/(g_i-1)\) if \(g_i>1\). If \(g_i\le1\) no strictly growing positive start exists for that prefix. These are exact real thresholds before rounding to the word's one dyadic residue.

There is a much stronger address cost for a repeated block \(w^m\) with \(A=3^s>B=2^l\). Write its real fixed point as
\[
x_*=\frac{C_w}{A-B}=\frac pq\quad\text{in lowest terms},\qquad q\text{ odd}.
\]
The repeat acts by \(x_*+(A/B)^m(x-x_*)\). The reduced fixed point lies in the block cylinder: intermediate divisions are valid in \(\mathbb Z_2\) because the word's affine congruence has a unique solution modulo \(B\). Equivalently, compare the single cylinder with the formal fixed point modulo \(B^m\). It follows that all integer starts in the repeat cylinder satisfy \(qx-p\equiv0 \pmod{B^m}\). For an actually growing start \(x>x_*\) the quotient \(u=(qx-p)/B^m\) is a positive integer. Therefore
\[
x\ \ge\ \frac{b_w}{g_w-1}+\frac{2^{lm}}q,\qquad
T_-^{lm}(x)-x\ \ge\ \frac{3^{sm}-2^{lm}}q.
\]
The exact smallest growing address uses the least positive \(u\equiv-p(B^m)^{-1}\pmod q\). If a prefix \(v\) (any word) precedes the repeat, then the stronger positional inequality is \(g_v x-b_v\ge p/q+B^m/q\), or \(x\ge (b_v+p/q+B^m/q)/g_v\). This bounds a clean growth run even deep inside an otherwise irregular orbit; it is not uniform root-level escape control for arbitrary words.

For \(1110\), \(A=27,B=16,C_w=19\) and \(p/q=19/11\). The only possible positive integer below the fixed point is 1, which is not in the cylinder (it has word 1111). Hence the ordinary least positive addresses and their exact gains are
\[
a_m=\frac{19+u_m16^m}{11},\qquad
T_-^{4m}(a_m)-a_m=\frac{u_m(27^m-16^m)}{11},
\quad
u_m=(5,1,9,4,3)_{\rm periodic}
\]
for \(m=1,2,\ldots\). The phase has period five because \(16\) has order five modulo eleven. The sharp inequality \(a_m\ge(19+16^m)/11\) is attained exactly at \(m\equiv2\pmod5\). The early values are \(9,25,3353,23833,285977\). No finite positive start can follow the infinite word. These are height bounds for integers, not just assertions about a formal \(2\)-adic lift.

### Zeckendorf separates the carry from the actual address

Interpret the very same string independently as Fibonacci place values, with the first bit at \(F_2\). Its Fibonacci value \(Z_m\) has exact normal form
\[
Z_m=\sum_{j=1}^m(F_{4j-2}+F_{4j-1}+F_{4j})
=F_2+F_{4m+1}+\sum_{j=1}^{m-1}F_{4j+3}.
\]
The base case follows from \(2F_4=F_5+F_2\). Inserting the next triple gives \(F_{4m+5}+F_{4m+2}\); the old leading term \(F_{4m+1}\) then combines with \(F_{4m+2}\) to make \(F_{4m+3}\). All retained indices are nonconsecutive. Thus the low unit stays, one localized carry advances at the front, and each level leaves one new atom. The same \(Z_m=2\sum_{j=1}^m F_{4j}\) satisfies \(Z_{m+2}=7Z_{m+1}-Z_m+6\), since advancing four Fibonacci indices has trace seven and determinant one.

In the repo's [two-coordinate Zeckendorf carry color](../area840_zeckendorf_operation_strands_20261201/README.md), \((Z_m\bmod2,\lfloor\varphi^{-2}(Z_m+1)\rfloor\bmod2)\) is always \((0,0)\). The shifted digit sum is the floor: \(\varphi^{-2}F_i=F_{i-2}+(-1)^i\varphi^{-i}\), and the error including the added unit lies between 0 and 1 (the sign is positive at \(i=2\), the odd indices start at 5 and are nonconsecutive). Modulo two, both the unshifted and shifted raw triples sum to zero, by Fibonacci period three; the F-recurrence used in normalization also holds after shifting indices. This gives an exact hostile example for a small color: all five integer address phases collapse to one Fibonacci color. The normal form grows on the scale \(\varphi^{4m}\) whereas the actual least address grows on the scale \(16^m\), so even the complete finite carry rule does not itself estimate the real start. The useful invariant is the dyadic quotient \(u_m\), not a count of ones or the bounded Fibonacci color.

Run **node audit.js** to replay the graph certificates and the first 100 dyadic/golden identities.
