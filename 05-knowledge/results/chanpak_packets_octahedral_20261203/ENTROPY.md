# Predicting the four donor arcs from three-site cuts

**FINITE-EXACT.** Among all $2^{28}$ tournaments on eight named sites, each of the four upper donors in the [prime switch constructions](DONORS.md) has exactly two boards with its labelled table of cut entropies. They are the given board and its literal converse on the same labels. The **56 three-site cuts alone** give these same two candidates. One fixed calibrated direction, on pair $(0,1)$, resolves all four cases. With the donor mark and receiver supplied, the unique arc reaching each target then follows by testing the 28 donor arcs. No further conditioned observation is required in this model.

For a board with zero-diagonal adjacency $A$, the observation on $S$ is
$$E(S)=\operatorname{rank}_{\mathbb F_2} A[S,S^c]+\operatorname{rank}_{\mathbb F_2} A[S^c,S].$$
The observed value is the sum of the ranks. The two directional ranks are not supplied individually. Converse transposes and interchanges the two blocks, preserving the entire labelled menu. A cut on three sites here uses all five remaining sites across the cut.

| Upper donor mask | Donor mark | Receiver $(h,r,s)$ | Only successful donor arc | Actual host heights | Host start with the converse donor |
|---:|---:|---|---|---|---:|
| 72,097,923 | 3 | $(1,1,1)$ | $(0,2)$ | $215\to211$ | 191 |
| 72,089,606 | 7 | $(3,3,1)$ | $(0,2)$ | $423\to421$ | 1,393 |
| 176,178,065 | 6 | $(1,1,1)$ | $(1,3)$ | $425\to421$ | 795 |
| 54,804,616 | 7 | $(9,25,1)$ | $(3,4)$ | $2951\to2947$ | 16,357 |

Masks use the lexicographic order on unordered pairs with a set bit for the higher site beating the lower. For every upper board, among all 28 reversals the displayed arc is the sole one achieving its absolute landing with its named receiver and the sole one preserving $(a,b)$ while increasing $e$ by the prescribed gain. For the converse board, none of the 28 flips reaches that same target with the same receiver and named donor port. Thus raw entropy alone cannot guarantee that the proposed action succeeds. If promised in advance that *some* flip lands on the target, that promise itself selects the sheet. Conditional on no such promise, one calibration bit is sufficient and necessary to distinguish success here.

**Proof by finite exhaustion.** Use one representative of each of the 6,880 ordinary isomorphism classes, including the reducible classes. Assign each vertex the sorted list of the 21 observed three-site cuts containing it. The multiset of eight such vertex signatures must match that of the donor. For each of the four targets only two representative classes survive this first test. Enumerate every permutation matching the vertex signatures, check all 56 individual labelled values, and relabel the tournament itself. The union gives the pair stated above. Larger cuts cannot resolve converse. On each surviving board compute the rooted profiles before and after each arc reversal by integer subset recursion and apply $ah+br-es$. The two receiver profiles in the matched factor-four example stay fixed during its separate trials. [Eight-site class archive](../a000568_intransitivity_families_20261026/data/classes_n8.tsv) · [Subset recursion and literal one-contact hosts](DONORS.md)

**Cut-size threshold.** Even taking every cut of one or two sites plus the calibration at $(0,1)$ fails for each donor. In the table order above, alternate masks 176,431,235; 196,337,534; 83,903,377; 55,853,192 have precisely the same observations of those sizes and the same calibrated bit. Switching the proposed donor pair with the prescribed mark and receiver produces respectively 219, 1,429, 379, and 3,279. These witnesses establish the least maximum cut size of three for this fixed-gauge experiment. The result does not assert that all 56 triple cuts are individually required.

Run `python3 -B entropy_donors.py` here. [Exact replay](entropy_donors.py)
