# Two distinct nines one physical switch away from eleven in the additive digits

**FINITE-EXACT.** Fix the five vertices \(S=\{0,1,2,3,5\}\subset\mathbf F_{11}\). Choose a sign mask \(m\) on the five differences \(d=1,2,3,4,5\), with bit \(d-1\) selecting \(+d\) and its absence selecting \(-d\). Direct \(x\to y\) if \(y-x\) is selected. Only \(\{1,5\}\) has difference \(\pm4\), and only \(\{0,5\}\) has difference \(\pm5\). Thus these are two independent **physical** arc switches. Their four states are

| Mask | Height | Isomorphism code |
|---:|---:|---:|
| 18 | 11 | 12 |
| 2 | 9 | 10 |
| 26 | 9 | 8 |
| 10 | 9 | 8 |

The code is the minimum upper-triangle bit mask over vertex orders, in lexicographic order of index pairs starting with bit zero. At mask 18 flipping the difference five gives mask 2, while flipping the difference four gives mask 26. The two neighbors have the same height and score sequence \((1,1,2,3,3)\), yet their canonical codes differ. The fourth state explains a feature of the merged metagraph: reversing the difference five from mask 26 gives a distinct labeled tournament in the same isomorphism class. On the same five points masks 3 and 11 exhibit the single flip \(11\leftrightarrow13\).

**PROVED.** There is a sharp density obstruction to this picture. On any subset \(S\) of a cyclic group of odd prime order \(p=2k+1\), the number of edges in a nonzero difference class \(\{d,-d\}\) equals \(|S\cap(S+d)|\ge2|S|-p\). Thus no rule switch is a single physical edge above size \(k+1\). At size \(k+1\) a singleton difference forces the entire marked set, up to an affine relabeling, to be the interval \(0,1,\ldots,k\). Indeed in the cyclic word in steps of \(d\) there is exactly one adjacent pair of ones, and there are \(k\) ones-to-zeros transitions and \(k\) zeros. The word alternates except at the one double. Its ones form an arithmetic progression of step \(2d\). On that interval the difference multiplicities, in its progression coordinates, are \(k,k-1,\ldots,1\). There is only **one** individually reversible edge. Reflection in the interval midpoint reverses every arrow of every difference rule, so both endpoints are self-converse. When \(p\equiv3\pmod4\) the interval has even order, hence both heights are one modulo four by [THM-791, companion laws](../../../01-canon/theorems/THM-791-H-companion-laws-to-the-transitivity-flow.md). This rules out gain two at the maximum marking density for every such prime.

For 11 the examples above show that five is **exactly** the largest subset size supporting a physical gain of two under a difference-rule edit. At six sites the possible unordered height pairs are \((1,17),(17,29),(29,45),(33,41),(41,41),(41,45)\). Above six even a single isolated edge disappears. Across all five-site subsets and sign masks the unit pairs are \((3,5),(9,11),(11,13),(13,15)\). Run [isolated_digits.py](isolated_digits.py) for the complete finite census.

## One elliptic group difference carries every even gain

**PROVED.** On any rational elliptic curve with an infinite-order point \(P\), all nonnegative even unrestricted Hamiltonian path gains can be programmed by changing the comparison on the same group difference \(\{4P,-4P\}\). For gain \(2x\) the marked set has exactly \(5+\operatorname{bitlength}(x)\) points. The rational comparison can be chosen for each finite marked set.

Indeed use the same five multipliers \(S\) and the real odd-function comparison of [the elliptic construction](ELLIPTIC.md). The six possible coordinates between zero and five do not wrap modulo eleven. Each selected integer difference therefore gives a consistent prescribed sign on the elliptic differences. In vertex order \((2P,0,5P,3P,P)\), masks 21 and 29 give exactly the labeled rows \((14,28,24,16,1)\) and \((14,28,8,16,5)\). These are the two nine-path seeds of the [marked binary extension theorem](../torsion_24_prime_graphs_20261129/NINES.md). Their differing edge joins \(P\) and \(5P\); the marked root is \(P\).

For the successive binary digits of \(x\) append points with multipliers \(11,33,99,\ldots\). Each new multiplier exceeds twice the previous maximum. Its positive differences to earlier points are distinct and exceed every previous difference. Interpolation can therefore assign every required root contact and every other new edge independently. The two interpolating sign tables differ at \(4P\) alone on the marked set. Applying the binary extension theorem gives the asserted gain. The same five points explain a merger, two inequivalent neighbors, and a hidden split in a homogeneous receiver. Selecting the lower **height** at a prescribed gain still requires another coordinate.
