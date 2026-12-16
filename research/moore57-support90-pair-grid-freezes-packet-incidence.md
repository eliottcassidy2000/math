# The Moore-57 pair grid freezes the packet incidence near the edge budget

2026-12-16. Extend [Hadamard's common pair-grid read](https://github.com/eliottcassidy2000/math/blob/a9e7ea7f1fb5d0904bbfd2defee9ad4ef7f02af0/research/moore57-support90-joint-packet-gram-on-pair-grid.md) for a hypothetical 90-site equality eigenword. Fix the named supports and cycle graphs C±, the support-to-five-packet incidences N±, the complete induced graph on both five-packet pools (U±,S), and the exact induced graph H on the named 45×45 two-packet grid. We show that with at least 27 same-sign five-packet edges per sign these data permit **at most one extension of the five-packet–grid incidence**. This is uniqueness of a particular step, not an exclusion or uniqueness of the whole Moore graph.

## A vertex's missing coordinate slots are partitioned by its five-packets

Let K± be the 90×2025 five-packet–grid incidences, and R± the indicator maps from the 45 support addresses to the corresponding grid rows or columns. The grid-to-support block of A²+A gives
```
K_+^T N_+^T = J − R_+^T(I+C_+) − H R_+^T,
K_-^T N_-^T = J − R_-^T(I+C_-) − H R_-^T.
```
There are no other routes, because an anchor meets only its support cycle, five-packets of the same sign, and its named grid line. Thus for a grid cell p the right-hand side denotes its missing *eligible* row/column slots after excluding its own and its two cycle-neighbor coordinates; every entry is 0 or 1. On either sign it is partitioned into five-element anchor blocks, one per neighboring same-sign five-packet. Two distinct blocks of one sign meet in at most one anchor (girth). The common number a(p) of neighboring five-packets of each sign is read directly from the H-degree: deg_H(p)=42−5a(p).

Two distinct partitions of the same set using these blocks must differ in at least **five** blocks on each side. To see this, remove common blocks. Any remaining new block needs five old points and meets each removed old block in at most one. Hence K± is uniquely determined in every column with a(p)<=4. For a=5 an ambiguity, if any, is precisely two transversal partitions of 25 named slots, every old block meeting every new block once.

## A paired incidence trade must change at least twelve grid cells

Fix one sign. Since the five-packet graph is also held fixed, both coordinate marginals for every five-packet are fixed by the support-to-five-packet blocks:
```
R_+ K_+^T = J−(I+C_+)N_+−N_+U_+,
R_- K_+^T = J−N_- S^T.
```
The corresponding formulas for K_- come by swapping signs. Suppose two admissible K_+ extensions differ, and let D be the set of grid cells whose old and new five-packet sets differ. At each p in D at least five old packets are removed. For each of those packets, its fixed row and column marginals demand a gained cell q in p's row and a gained cell r in p's column. No two removed packets can choose the same pair (q,r), since they would share two grid neighbors in the new completion. Thus if d_R(p),d_C(p) count the other D-cells on p's row and column, then
```
d_R(p)·d_C(p)>=5
```
on every cell of D. In bipartite language every edge ij of the row–column incidence graph of D satisfies (deg i−1)(deg j−1)>=5.

This forces |D|>=12. If the maximum row degree is at least six, its columns have degree at least two; if the maximum is four or five, every used column has degree at least three and there are at least four of them; if the maximum is three, every used column has degree at least four and there are at least three; if the maximum is two, every used column has degree at least six and there are at least two. Maximum one is impossible. At twelve edges equality in those counts forces a full 2×6 or 3×4 rectangle, up to transposition: the degree requirement at vertices on the lower-degree shore forces every higher-degree vertex to use all their columns.

Finally use the [exact packet defect budget](https://github.com/eliottcassidy2000/math/blob/6bc0932b0be7cae180af063df15453d935005da8/research/moore57-mod-five-equality-five-packet-edge-budget.md): total defect is 1320−26e for e same-sign edges per sign, and every ambiguous two-packet has a>=5 and therefore costs (a−1)(a−2)>=12. A trade would spend at least 144. The stronger signed-neighbor count below gives a lower bound of 624 on the budget of any trade.

The argument transfers the [static-port measurement](https://github.com/eliottcassidy2000/math/blob/389b910ddecabf9e3766927465d0819a462e0e06/research/moore57-grid-trade-static-projector-local-frozen-ports.md) to labeled five-block partitions, the [two-ended interval bank](https://github.com/eliottcassidy2000/math/blob/9e960092ed7e27bb2559abe63be65de57cdbbd7f/research/gilbreath-two-apex-distinct-interval-one-error-bank.md) to a simultaneous row/column defect, and the [octavic joint cross-pair test](https://github.com/eliottcassidy2000/math/blob/2a0ff4fe375c9de6046a105011f995be942b1de9/research/octavic-even-address-sharp-rational-pair-power-depth.md) to the requirement that one packet satisfy two named margins at once. None is an assumption of the hypothetical graph's existence.

## Negative-source pairs increase the trade floor from 144 to 624

Use [Parmenides's signed baseline](https://github.com/eliottcassidy2000/abstract-structures/blob/fc7f36aeb5b34aaed383805ba6c02d6abcced111/abstract-concepts/moore57-mod-five-packet-edge-boundary-negative-source-pair-veto.md): b=a−1 on five-packets and two-packets, b=a−2 on zero-packets, and b=0 at the support. At a two-packet, Ab=12−7a, so any target with a>=5 needs incoming negative weight at least 23. A negative source of weight w=1 or 2 costs c=2 or 6 in the defect budget, respectively. If such a source neighbors r chosen targets, the elementary inequality
```
w r <= c/2 + binom(r,2)
```
holds in both cases (for w=2 the difference is (r−2)(r−3)/2). Summing these binomial terms is a named pair count: any two targets share at most one source, and targets sharing a row or column already share their support anchor, so they cannot share a negative source.

Let a proposed trade have t changed grid sites. Its targets themselves cost at least 12t; none is a negative source. If 12<=t<=16, use all t targets. There are at least ceil(5t/2) pairs on a common line, because each edge of the change-support graph has (deg i−1)+(deg j−1)>=5 and summing those endpoint contributions counts pairs twice. The negative-source cost is therefore at least 2[23t−binom(t,2)+ceil(5t/2)], and the total defect is at least 64t−t²>=624. If t>=17, use any twelve targets and ignore their common-line restriction: the negative-source cost is at least 2(276−66)=420 and 12t+420>=624. Thus **no trade at e>=27**, since 1320−26·27=618.

A separate decoder consequence needs no assumptions about the five-packet adjacency U±,S: there are no grid cells of a>=5 when e=49. A single such target and its required incoming negative weight demand at least 12+2·23=58 units, exceeding the budget 46. For e=47 or 48 at most one grid cell has a>=5, since two targets would cost at least 24+2(46−1)=114. At e=46 or 45 there are at most two, since three would cost at least 36+2(69−3)=168. These are bounds on columns which can escape the purely geometric block-partition decoder, not proofs that those exceptional columns actually have multiple partitions.

## Removing the supplied packet graph: grid-only rigidity down to e=40

[Euler's decoder](https://github.com/eliottcassidy2000/math/blob/504dc7acfcc0264ff57da9dbb2ae72c96ff8e92f/research/moore57-support90-negative-budget-exact-pair-grid-decoder.md) uses the grid alone at e=47,48,49. The whole induced five-packet graph and its grid links are in fact uniquely determined by **H and the named anchor blocks** for every e>=40 (cycle graphs are named too). The proof allows up to four ambiguous columns and margins that change, instead of assuming the margins are known exactly.

Five cells with a>=5 would cost at least 5·12 + 2(5·23−binom(5,2))=270 defect units by the named negative-source bound. At e>=41 the budget is at most 254, so at most four cells can be ambiguous. For each fixed five-packet g, two completions agreeing on H and the anchor blocks can differ in at most those four grid positions. Its degree into the grid is a multiple of five; therefore that degree is unchanged, its number of same-sign packet neighbors is unchanged, and its cross degree (three more) is unchanged. In K it trades at most two grid positions for two others, so its row and column margins, viewed as sets of anchor labels, can each lose at most two labels and gain at most two.

Now test a changed row of either the same-sign packet adjacency U or the cross-packet adjacency S. If it loses k packet neighbors it gains k. Same-side support blocks of all the neighbors in either configuration are pairwise disjoint: if two neighboring packets shared an anchor, they and the row packet would form a four-cycle. Comparing the two named margins, the union of the lost blocks and the union of the gained blocks must overlap in at least 5k−2 anchor labels; this is true after removing unchanged blocks because each configuration was a disjoint union. But a lost block intersects any gained block in at most one label, so the overlap is at most k². For k=1,2,3,4 this is impossible. **Thus every changed row loses at least five actual edges despite the two missing margin labels.**

For U the symmetric decrease graph has minimum degree five on its affected set, and still has girth at least five. Its depth-two ball therefore contains at least 26 vertices, and the decrease graph has at least 65 edges, more than the at-most-49 same-sign edges. Thus U+ and U− are fixed. For S both banks have the same five-loss conclusion, so the [named support/edge/zero-packet pair bound](https://github.com/eliottcassidy2000/math/blob/381cdd5113d9e5b2263ea058cc75dfc84a0fdaef/research/moore57-support90-grid-margins-linear-program-unique.md) eliminates any change: after the five-loss reduction, its pair counting does not depend on how those five losses were forced. Hence S is fixed too. With the five-packet graph recovered, the preceding twelve-cell trade obstruction (or just the bound of four ambiguous cells) freezes K+ and K−. No lost margin is reintroduced as an assumption.

At e=40 the budget is 280, so there are at most five ambiguous columns (six would require 6·12+2(6·23−15)=318). It remains to justify unchanged packet degrees if exactly five columns are possible. A degree change, as a multiple of five, would require one five-packet g to gain all five grid neighbors or lose all five. In the completion in which it is adjacent to them, g is their shared neighbor. By the no-four-cycle condition *no other* source of negative residual weight can meet two of these five cells. The shared packet g itself carries negative weight at most one (it is a five-packet, not a zero-packet), so total negative mass must be at least 5·23−4=111. Its cost is at least 222, plus 60 for the five targets, exceeding 280. Thus packet degrees still agree. A changed row of K can again swap at most two cells, since swaps require equally many losses and gains and use at most five positions. The same five-loss argument fixes U and S, and hence fixes K. This is why the threshold is 40, not just 41.

## The odd-cycle side obstruction lowers the grid-only cutoff to e=30

The known degree-equality argument extends whenever there are at most eleven ambiguous grid cells. Five packets increasing their P-degree would each gain at least five cells and, in the new completion, any two share at most one gained cell. Their union would occupy at least 25−10=15 cells. So at most four packets increase degree and at most four decrease it (compare the old completion). Summing the known column equations N ΔK=0 over the grid rules out even these changes: every one of the five anchors of an increasing packet would have to be covered by one of at most four decreasing packets, each intersecting it in at most one point. All packet degrees are therefore fixed.

If t is the number of ambiguous cells, a row of K now swaps at most floor(t/2) cells. The signed five-loss proof applies without alteration for t<=7. Since eight ambiguous targets force at least 59·8−8²=408 defect units, this already covers e>=36. For e=32..35 there are at most nine ambiguous sites (ten need 490). For e=30,31 there are at most eleven (twelve need 564). We show the remaining cases.

Call a changed row of U or S **weak** if it loses fewer than five adjacency entries. Any weak row needs at least four moved anchor labels in each direction of its margin, since k lost/gained blocks with k<5 require at least 5k−k²>=4 removed labels and the same number of new labels. Thus it must swap at least four grid neighbors. For t<=9 there are at most three weak packets per sign: four four-subsets of t old grid cells have total multiplicity 16 and pair intersections summing to at least 16−9=7, exceeding their six allowed pair intersections. For t<=11 there are at most six weak packets: seven four-subsets would have total multiplicity 28, and even the most even assignment on eleven cells has pair sum 5+6·3=23>21. These estimates apply to the degree-limited subset of changed rows, not the full pool.

First freeze U. Its decrease graph is symmetric on all changed packets. Call a row losing at least five entries strong. If any strong row exists there are at least eleven changed packets, since its equally many losses and gains go to disjoint changed packets. In the e<=31 case the changed count is at most floor((2e+4·6)/5)<=17, since there are at most six weak rows and at most e old edges. A radius-two ball around a strong row with r weak neighbors has size at least 26−4r: just the strong neighbors each supply at least four distinct further sites. Thus each strong row needs at least three weak neighbors. The named weak-neighbor pairs then give at most five strong rows (15 possible pairs, at least three per row). Hence there are at most eleven changed rows, so each strong row actually needs four weak neighbors. The same pair count gives at most two strong rows and at most eight changed rows, contradicting eleven. For e=32..35 replace six weak rows by three and 17 by 16; each strong row again needs three weak neighbors, so there is at most one strong row, an even quicker contradiction.

If every changed U row is weak there are at most six affected packets, hence each loses at most two edges (the disjoint gains are also inside that set). Losing two would require a margin difference on at least 2(10−4)=12 labeled anchor rows, more than t. So all lose one edge and receive one: the symmetric difference is a single alternating four- or six-cycle.

- **Six-cycle:** the rows touched by the comparison must contain the nonconstant membership positions among the three anchor blocks of either alternating shore of that cycle. Outside touched rows, successive block indicators on a shore agree, hence all three do. If their common outside part is empty their union has size at least 15−3=12. If it is nonempty, there is exactly one common point, which exhausts all pair intersections, and the other 12 points are distinct. Either way at least twelve touched anchor rows are required, impossible.
- **Four-cycle:** the two opposite pairs have equal-and-opposite margin differences, each supported on at least eight anchor rows. Let m be the number of occupied grid rows in the t ambiguous cells. These supports intersect in at least 16−m rows, of which at least 16−t>=5 contain just one ambiguous cell. Such a cell is initially a neighbor of one packet from each opposite pair (its single signed change has to realize the margin). Among the four possibilities, two are old U-edges and cannot share a grid neighbor at all. Each other pair can share at most one grid neighbor by no four-cycles. So there are at most two such rows, contradiction.

Thus both U blocks are fixed. Now compare S. Weak packets cannot occur on both shores: a weak minus row swaps at least four neighbors, and its **own minus-anchor** margin is fixed because U− is fixed. Its swapped cells therefore use at least four disjoint pairs in distinct grid columns, so D occupies at most t−4<=7 columns. A weak plus row would need its **opposite minus-anchor** margin difference supported on at least eight columns, impossible. Swap signs if necessary.

It remains to apply the pair bound with weak rows on just one shore. Let k be that changed shore, l the other, w an upper bound on weak rows (3 for e=32..35, 6 for e=30,31). Each strong row has a>=2. In the k-bank common support, internal edges, and zero neighbors therefore give the same exclusion formulas as in the exact-margin proof, but lower degrees are relaxed to 0 at up to w rows. In the l-bank there is no relaxation. With
```
B(x,w)=2x²/9+2x−max(0,2x−2w−e)−max(0,25x−6w−955)
```
one needs 10l<=B(k,w) and 10k−10w<=B(l,0), and k<=e+w, l<=e. A changed cross row has both a loss and a gain, so l=1 is impossible. At l=2 it can lose only one edge, but the two strong columns demand at least ten losses total. The exact integer check below leaves no candidates with l>=2 and (l>2 or k>=10). That fixes S, and the earlier two-margin trade bound then fixes K.

```js
for(let e=30;e<=35;e++){
 const w=e<=31?6:3;
 const B9=(x,w)=>2*x*x+18*x-9*Math.max(0,2*x-2*w-e)-9*Math.max(0,25*x-6*w-955);
 for(let k=1;k<=e+w;k++)for(let l=2;l<=e;l++){
  if(l===2&&k<10)continue;
  if(90*l<=B9(k,w)&&90*(k-w)<=B9(l,0))throw Error([e,k,l]);
 }
}
```
Thus the grid-only uniqueness cutoff in this proof is **30** internal packet edges per sign. For e=29 the budget permits twelve ambiguous columns, exactly where the same-shore six-cycle obstruction no longer follows from the number of occupied rows. This is a new surviving comparison case, not a counterexample.

## The twelve-cell frontier at e=29 is also rigid

At e=29 the budget is 566 and at most twelve cells have a>=5 (thirteen need 598). If at most eleven are ambiguous the preceding structural arguments still apply: for U the bounds e<=31 and at most six weak rows suffice, and for S the one-weak-shore arithmetic loop can include e=29 as well. In that loop the only extra cases after l>=2 are (7,2), (8,2), (8,3), (9,2), (9,3). Each is impossible because every changed row loses at most floor(l/2) edges, whereas the l strong columns need 5l losses.

It remains to treat exactly twelve ambiguous sites. Degrees still agree: five gaining (or losing) packets would need a union of at least fifteen sites, and any degree change therefore gives one to four gaining/lost five-blocks on each sign; the equality N ΔK=0 rules that out as before. A weak packet has at least four lost grid neighbors, and there are at most nine weak packets per sign: ten four-subsets in twelve cells must share at least 48 pairs counted with multiplicity (eight cells of multiplicity three and four of multiplicity four minimize this), more than the 45 distinct packet pairs. All twelve high targets cost at least 144, and their negative sources cost at least 420, leaving just two defect units for other expenses. A strong U row would have a>=5 and itself cost at least 12, impossible. A weak U row with k>=2 lost entries would have a>=2 (positive b), and would have at least four old contacts to the high grid sites. Their required negative mass would then exceed 276 by at least four, forcing at least eight more defect units, also impossible. Consequently any U trade reduces to alternating cycles of single losses and gains on at most nine packets.

The four-cycle argument still applies, since it needs only t<14. A six-cycle forces at least twelve occupied coordinate lines by its three-block projection. An eight-cycle actually needs more than twelve: the four blocks of an alternating shore have union of size at least 20−6=14 if no common point is outside the occupied lines; if one common point is outside, all four pairwise intersections are exhausted and the sixteen other points are distinct. Thus only the six-cycle could survive, with all twelve grid cells in distinct coordinate lines. In that case the margin difference on a coordinate line is a cyclic difference of three membership bits on each parity shore, so it has at most one negative entry per parity shore, hence at most two lost five-packets at the grid cell on that line. Any changed K column needs at least five losses. This contradiction freezes U.

For S call a changed row weak when it loses fewer than five neighbors. If weak packets are present on both shores, then D occupies exactly eight row labels and eight column labels: each weak packet has an opposite margin varying on at least eight labels, while its fixed own margin pairs at least eight cells into four same-coordinate pairs, leaving at most eight distinct labels in that direction. There are therefore singleton coordinate lines in both directions. A changed cell on a singleton row cannot change its plus-packet set (U+ is fixed); any minus packet changing there must be an altered S-column, since otherwise its opposite-anchor margin on that singleton row could not change. Thus there must be at least five altered S-columns. Likewise there must be at least five altered S-rows. However each shore has at most two weak packets: the four doubled coordinate lines (and four singleton lines) are forced by equality in the bound of eight distinct labels, so their weak packets choose one cell from each of four pairs. Two such choices can agree in at most one pair (no four-cycle); among three choices on four binary pairs at least four pair agreements would result, exceeding the three allowed. The integer pair census with w=2 on both shores allows only changed banks of size at most two, impossible.

If there are weak packets on at most one shore, use w=9 on that shore and w=0 on the other. The same integer inequalities at e=29, with l>=2 and the degree condition 5l<=k floor(l/2), leave only (k,l)=(10,4). In that case every one of the ten changed rows must lose exactly two entries, since the four strong columns require at least twenty losses and there are at most two per row. Thus all ten rows would be weak, exceeding nine. This fixes S and hence K at 29 as well. Both terminal checks are reproduced by:
```js
const B9=(x,w)=>2*x*x+18*x
 -9*Math.max(0,2*x-2*w-29)-9*Math.max(0,25*x-6*w-955);
for(const [w,v] of [[2,2],[9,0]]){
 const z=[];
 for(let k=1;k<=29+w;k++)for(let l=1;l<=29+v;l++){
  if(90*(l-v)>B9(k,w)||90*(k-w)>B9(l,v))continue;
  if(v===0&&(l<2||5*l>k*Math.floor(l/2)))continue;
  z.push([k,l]);
 }
 const want=v?[[1,1],[1,2],[2,1],[2,2]]:[[10,4]];
 if(JSON.stringify(z)!==JSON.stringify(want))throw Error([w,v,z]);
}
```
Therefore the grid-only reconstruction now holds for e>=29. The gain uses the negative-source budget twice: it limits the number of candidate cells, and at the twelve-cell frontier it also prevents the higher-degree packet switches that a bare positional decoder would allow.
