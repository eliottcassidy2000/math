# The intermediate states of the four-flip repair

Start at the upper intermediate board of the [marked Pollock construction](../paley21_quintic_ports_20261203/PORTS.md). After identifying terminal right labels 3 and 4 by their transposition, the three physical reversals are \(A:4\to3\), \(B:6\to7\), \(C:7\to1\) in local right labels. The fourth edit exchanges suffix ranks 3 and 4. The transposition chooses the terminal labelling and contributes no physical flip.

## Only two of the sixteen states satisfy the marked identity

**FINITE-EXACT right responses.** The table uses the dual of each physical right factor with root 7. Its profile \((H,R,E)\) counts spanning paths, ordered path covers cut before the root, and spanning paths ending at the root. The last column counts directed paths starting at that root on one, two, three and four distinct vertices.

| Reversed core arcs | \((H,R,E)\) | Root-starting prefix counts |
|---|---|---|
| None | 343, 343, 103 | 1, 1, 3, 7 |
| A | 299, 299, 91 | 1, 1, 3, 8 |
| B | 103, 103, 103 | 1, 0, 0, 0 |
| AB | 91, 91, 91 | 1, 0, 0, 0 |
| C | 563, 617, 103 | 1, 2, 7, 19 |
| AC | 509, 551, 91 | 1, 2, 7, 20 |
| BC | 377, 377, 103 | 1, 1, 4, 12 |
| ABC | 343, 343, 91 | 1, 1, 4, 12 |

**PROVED.** For every nonempty left rooted tournament of profile \((h,r,e)\), the change in the joined path count is \(h\Delta H+r\Delta R-e\Delta E\). The two extremes have changes 0 and \(12e\). The three rows A, B and AB lie strictly below zero, since \(r\ge h\ge e\) and \(h\ge1\). The three rows C, AC and BC lie strictly above \(12e\) by the same inequalities. Here \(r\ge h\) follows by cutting a spanning path immediately before the root. This uses the [THM-4866 rooted join formula](../../../01-canon/theorems/THM-4866-single-cycle-floor-bottom-band-uniquely-hamiltonian-one-arc-lorentzian-joins-and-crevasses.md).

In the marked examples \(e=1\). The core edits keep the five marked outdegrees fixed because four marks lie in the suffix and one lies on the left. The suffix reversal changes just one marked index, so its two possible values for \(2S+1\) differ by \(2[F(4)-F(3)]=12\), with \(F(j)=\binom{j+1}{3}\). It preserves the ordinary path count because both suffix orders are transitive. Thus, when the starting calibration holds, the only states of the four-dimensional flip cube with \(H_{\rm joined}=2S+1\) are the unedited and fully edited corners. In particular BC already supplies the marked pentagon gain described below but changes the joined path count by \(34(h+r)\).

## Exactly which marked pentagons survive

**PROVED.** In the family \(p_k=92120\cdot2^k-9519\), \(k\ge0\), the final upper repair destroys exactly \(k+10\) and creates exactly \(k+11\) labelled directed pentagons through the designated left vertex \(w\). Count cycles up to rotation by starting each traversal at \(w\). Every mixed cycle uses the only arc from right to left, entering at the left root \(a\). In the left chain, \(w\) has \(k+2\) later sites. The other five outneighbors of \(a\) all precede \(w\).

* With two left vertices, the left segment must be \(a\to w\). The three-site right segments, read in the dual from root 7, change from \((7,6,z)\) for \(z\in\{1,4,8\}\) to \((7,1,z)\) for \(z\in\{2,3,4,8\}\). All three old segments disappear and all four new ones appear.
* With three left vertices, paths starting \(a,w\) have \(k+2\) choices for their last vertex. Paths ending at \(w\) have five possible middle vertices. Each of these \(k+7\) segments loses the old right pair \((7,6)\) and gains \((7,1)\).
* With four left vertices, the right segment is just vertex 7. Those cycles and all cycles internal to the left survive. The downstream suffix cannot enter a cycle containing \(w\).

At \(k=7\), exactly **515 survive, 17 disappear and 18 appear**, giving \(532\to533\). At \(k=11\), exactly **1,057 survive, 21 disappear and 22 appear**, giving \(1,078\to1,079\). The integer labels 17 and 18 in the square-sum construction coincide with the turnover counts in the first example; \(k=11\) displays the dependence on the chosen left board.

Run `python3 -B cube_check.py` in this directory for all eight right responses, the sixteen marked states on the two published hosts, and direct comparison of the labelled cycle sets.
