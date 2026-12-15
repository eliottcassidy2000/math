# Two-fold threshold rank: local turns and exactly one kind of skip collision

The [one-row turn obstruction](https://github.com/eliottcassidy2000/each-problem/blob/c4486b6af607c680fa43951a83d8b6534bc0eb57/gilbreath/threshold-sweep-turn-collision-exact-last-layer.md) counts equal distances in adjacent rows. There are also unavoidable equalities that skip a row. Their first form is completely local, classifies every two-layer skip, and occurs on unedited consecutive primes in one residue class modulo four.

**Result.** Start with any real tape U, retain the names of every within-row edge on rows 0, 1 and 2 of the adjacent absolute difference array, and sweep a common positive threshold. On a nonempty open sign chamber, the generic rank defect of this bank is exactly
```
(number of strict turns in rows 0 and 1)
 + (number of strict five-address skip configurations in row 0).
```
Here an entry is a strict turn if it is outside the closed interval between its two neighbors. In a five-address window (a,b,c,d,e), a strict skip configuration means b is a turn in (a,b,c), d is a turn in (c,d,e), and c is a turn in (a,c,e). If so, the original edge (a,e) and the edge between the outer two row-2 entries on that window have exactly the same magnitude, although the row-1 outer edge need not have that magnitude. A generic statement means outside the finitely many proper linear hyperplanes on which distinct symbolic forms happen to coincide, or a distance is zero.

## All two-layer skips, not just examples

In a sign chamber all rows are linear functions of the original tape. Each signed fold sends U to the signed incidence differences of a path, a surjective linear map on the ambient coordinate spaces. Thus any row may be used as a free formal tape when classifying a comparison to its next two rows. Its own edge forms are distinct up to sign. Under repeated folds, an entry has formal support within its dependency interval, with both extreme coefficients nonzero (each is a product of signs). Consequently two structurally equal edges must have the same extreme input endpoints, even if they are at different depths.

Take an edge on a free tape U with endpoint gap h. The only candidate two layers later with the same endpoints joins the two folded three-input panes at starts i and i+h−2. Thus h≥3. Each pane based on adjacent signs ε,η and second-fold sign τ has formal coefficients
```
(τε, −τ(ε+η), τη).
```
If h=3 the panes start one apart. Their difference has two interior coefficients that are sums of three signed units, and hence cannot vanish. If h≥5, the panes have disjoint supports and each has a nonzero interior endpoint not shared with the other pane; again there is no equality. Only h=4 remains, and the panes then meet at c. The b and d coefficients vanish exactly when the first two required turns occur. The panes then read |c−a| and |e−c|. Their difference has magnitude |e−a| as a linear identity precisely when the third turn occurs. This proves necessity and sufficiency.

A one-layer collision is exactly the already known turn at gap two: farther-apart panes are disjoint, and the neighboring panes cancel their shared coefficient only at a turn. In a bank through row 2 the turn pairs are disjoint. A two-layer skip adds an extra equality by joining a row-0 gap-four edge, which appears in no turn pair, to its row-2 gap-two counterpart. Two skips cannot share either label. Thus these identities are independent and account for the entire generic defect. For *any* larger finite depth bank, the count of one-layer turns plus all such two-layer skips is still a rigorous lower bound on defect: each skip adds a new leaf of gap four to the matching of gap-one/gap-two turn pairs. More distant skips are not classified here. Checked the exact through-two rank on coefficient arrays for 3,500 deterministic tapes.

## Actual consecutive-prime control

Take 11621, 11633, 11657, 11677, 11681, 11689. They are consecutive primes and all are 1 mod 4. Their half-gap tape is (6,12,10,2,4), followed by (6,2,8,2) and (4,6,6). The outer magnitudes of the half-gap tape and its two-fold tape are both 2, whereas the intervening outer magnitude is 4. The first and third triples (6,12,10) and (10,2,4) turn, as does (6,10,4). This is a skip identity, not a numerical coincidence from testing an overcoarse mesh. A direct sieve through 10,000,000 finds 806 six-prime runs in a common mod-four class with this strict configuration and unequal outer half-gaps, counting both signs of each strict turn. No claim about their limiting frequency is made.

The [translated-address fold atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/translated-address-fold/README.md) suggests retaining dependency endpoints rather than just the reported distance. The [fixed-depth threshold sweep for actual primes](https://github.com/eliottcassidy2000/math/blob/c1cb7acdd937b7555611f332f23533f4a21ef324/research/gilbreath_one_prime_run_joint_fold_threshold_full_rank_20261215.md) confirms why its monotonically spaced construction avoids these identities. The [Gilbreath target sheet](https://github.com/eliottcassidy2000/each-problem/blob/main/gilbreath/README.md) is about the row beginning at 2; neither this collision nor the full-rank construction resolves that wall.
