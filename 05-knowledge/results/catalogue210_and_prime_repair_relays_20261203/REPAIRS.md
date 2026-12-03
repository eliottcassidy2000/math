# Square-labelled repairs, matching endpoint products, and doubled septics

## 2447: the literal square labeling, with smallest constrained prefix

For the actual 35-site [published +30 board](../square345_pollock_20261203/DISTANCES.md), the preceding oriented flips are \(10\to7,12\to7,13\to11,23\to15\), zero-based physical labels. Relabel core sites 0 through 14, in order, by
\[
 (1,12,16,17,20,25,15,2,27,28,7,3,14,6,10).
\]
Assign suffix sites 23 and 15 labels 4 and 5, and fill the other suffix sites with the remaining values through 35. The four actual arcs are then \(7\to2,14\to2,6\to3,4\to5\), of sums 9,16,9,9. The new directed pentagon at the core mark is \(1\to3\to6\to10\to15\to1\), with sums 4,9,16,25,16. The number of all directed rooted pentagons goes 28 to 29, and the square-supported count is 0 to 1. An ordered sink suffix cannot participate in that rooted cycle. The constrained ten labels lie in [1,15], the smallest possible prefix: the full square-sum graph through 14 is a tree, the union of \(8-1-3-6-10\) and \(3-13-12-4-5-11-14-2-7-9\), meeting only at 3.

## Which +12 and +30 can compose

The original two adjacent-rank moves \(3\to4\) and \(5\to6\) do not transplant as independent switches to this host. At final height 17129 with a 20-site suffix and fixed core rank 34, four distinct positive suffix ranks are either \(\{6,14,15,18\}\) or \(\{8,12,16,18\}\), neither containing both 4 and 6. The actual +12 need not use that one-row grammar.

**Verified alternative:** the upper counts \(17087\to17099\to17129\) and all five physical marks do compose. The rank lists are \((8,11,13,20,34)\), \((5,14,15,18,34)\), \((6,14,15,18,34)\). The mark at core site 0 sees \(27\to28\to29\) directed pentagons. The first move takes 15 flips (five core and ten suffix), and the second is the published four-flip edit. The lower pair \(2441\to2447\) can use the same five marked suffix vertices at each endpoint, with positive rank lists \((2,4,5,11,18)\) and \((2,3,8,10,18)\). The script stores the full matrices. These are checkpoint identities \(H=2\sum F(j)+1\), \(F(j)=(j^3-j)/6\), not a guarantee at every individual flipped arc.

An intermediate exact septuple is arithmetically impossible at 17099, which is \(5\bmod7\). If intermediate synchronization matters, replace the schedule by
\[
 (2441,17087)\to(2443,17101)\to(2445,17115)\to(2447,17129).
\]
The lower step is +2 and the upper step +14. The same five positive marks on each lane work at all four checkpoints, using an 18-site lower suffix and a 27-site upper suffix with the pentagon mark separate on the upper core. The upper pentagon counts are \(27,28,28,29\). This is a coherent checkpoint rail with actual finite arc reversals, not a universal prescribed-height generator. The +12/+30 chain and this longer checkpoint rail have different marked layouts.

## 3761 matches both physical factors and a literal entropy probe

The two one-arc landings are \(3765\to3761\) and \(26331\to26327=7\cdot3761\). Both gains factor as the same marked \(2\cdot2\) in disjoint induced subboards in the inherited [one-return-arc construction](../chanpak_absolute_entropy_27_31_33/TAIL.md). For the first version in the verifier, the donor profiles \((h,R,e)\) change only in \(e\) by 2 (from 14 to 16 and from 8 to 10). The right marked starts are 2 in both, and the fixed subsets in the donors each have two marked starts. This proves the product signal via the join formula, and full subset DP checks all four ordinary counts. Two different donors were needed. The supplied finite entropy panels, with a directed calibration, uniquely select their labeled donors. They do not assert that entropy alone would discover an arbitrary new switch.

There is a second pair of literal boards: the flips are both \(\{0,1\}\). The rank-sum cut \(S=\{1,2,5\}\) reads **4 before, 6 after on both**, so a *single common cut* detects both moves. Its three-site size is least for this pair because exhaustive cut enumeration gives exactly masks 38,98,134 among common distinguishing cuts of size at most three. The ordinary Hamiltonian counts and the two factors are checked independently from the full masks.

## 2647: a real ordinary pair, but no common marked product supplied

The actual marked landings \(2651\to2647\) and \(18531\to18529=7\cdot2647\) have products \(4\cdot1\) and \(2\cdot1\) under this construction. The former donor has a unique entropy panel with calibration included in the checker. There is also an ordinary equal-drop pair \(2977\to2647,\ 18859\to18529\), both losing 330, which does **not** certify the same marked product. We found no matched product in the searched kernel bank. This is not an impossibility for general tournaments or for larger donors.

## The same three dimension pairs give different doubled-septic outcomes

Use the [fixed matrix criterion](../septic_double_prime_seams_20261203/MATRIX.md) on the 5-twisted Tate family. In both prime cases the observed dimensions at \(p,2p,7p\) are \((0,0),(2,0),(0,0)\), as at 233 and 65537. They do not decide whether the specified golden unit survives.

- At \(t=5294=2\cdot2647\), \(t-1=67\cdot79\), and the cubic is the prime \(148147767167\). There is one split-prime column at 79 and no rows, so \(u\) survives all local tests, as it did for doubled 233 and 65537. The global lifting question is not settled here; we do not infer a rank bound or a class in \(\Sha\) from the Selmer dimension.
- At \(t=7522=2\cdot3761\), the split-prime columns are 109 and 3761; the cubic is the prime \(q=425145794387\), which imposes one row. In \(\mathbb F_{q^2}=\mathbb F_q[\varphi]\), \(\varphi^2=\varphi+1\), the golden \(u=1+\varphi\) has
\[
 u^{(q+1)/7}=368507460669+52533481770\varphi\ne1.
\]
The columns \(g_{109}=(4+5\sqrt5)/(4-5\sqrt5)\), \(g_{3761}=(71+16\sqrt5)/(71-16\sqrt5)\) have the square of that value. Thus the row in these bases is \((1,2,2)\); the two-dimensional kernel has generators \(g_{109}/u^2,g_{3761}/u^2\), not \(u\). **Here the golden class fails locally**, so it cannot be the same global obstruction as the two older cases.

Run the exact Node.js scripts [repair.js](repair.js) and [arithmetic.js](arithmetic.js). They cover the selected masks, entropy panel uniqueness, fixed mark rows and square labels; the conceptual scopes are as stated above.
