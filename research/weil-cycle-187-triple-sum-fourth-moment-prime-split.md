# Exact fourth moment of random zero-sum triples: the 2/3 characteristic split

2026-12-23 · cycle 68/223 · 000187. Read [pinned README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000187-3sum-worst-to-average/README.md). Independent combinatorial probability of uniformly labelled triples only; no solver reduction, attack, algorithm or security implication.

Let X_1,…,X_n independent uniform in F_q^r of cardinality N=q^r, q characteristic p. Count unordered triples of distinct labels with X_i+X_j+X_k=0, call Z, M=C(n,3). Then any at most three distinct triple events are mutually independent. The exact number D_p(n) of unordered four distinct triple sets with dependent incidence rows is
p=2: 15 C(n,5)+75 C(n,6),
p=3: C(n,4)+25 C(n,5)+45 C(n,6),
p≥5: 15 C(n,5)+45 C(n,6).
Every such dependent set has rank exactly three. Consequently
E C(Z,4)=C(M,4)N^(-4)+D_p(n)(N^(-3)−N^(-4)).
The first three binomial moments equal those of Bin(M,1/N); the fourth cumulant exceeds that binomial's by exactly 24D_p(n)N^(-3)(1−1/N). This distinguishes characteristic 2,3 even at fixed alphabet size comparisons across allowed fields; it is not a distribution claim about integer primes.

## Classification proof
Two distinct triples are independent. In a hypothetical minimal three-row dependence every used vertex occurs in at least two triples. Let a,b,c count columns of pair types 110,101,011 and t columns 111. Row-size equality forces a=b=c, and 2a+t=3; distinct rows force a=t=1. The three pair equations force all coefficients to be equal and twice each zero, hence p=2, whereas the triple column then forces zero. Thus three rows are always independent.

For four dependent rows the relation uses all four coefficients, every used vertex has degree≥2, and at most six vertices occur. Four distinct triples need at least four vertices. Over four used vertices, exactly all four faces of the tetrahedron occur; the incidence is J−I and is singular exactly in characteristic 3 (one relation).

At five used vertices the 12 incidences have only two possible degree multisets: (4,2,2,2,2) or (3,3,2,2,2).
* One universal vertex and four pair columns: the dual graph on four row names is 2-regular, and no isolated doubled edge component allowed (duplicate triples). Thus a simple four-cycle. Its alternating coefficient relation also sums to zero at the universal vertex. On a fixed five-set choose the universal name (5), then choose the cycle on the other four (3). 15 for every characteristic.
* Two triple columns omitting the same row: the omitted row must use all three remaining pair columns; they form a star with one edge to each other row. Center coefficient opposite to all three others, so the triple columns require 3 times that coefficient zero. Exactly p=3. Choose the two triple-column names in C(5,2)=10 ways; others are the three star leaves, giving exactly 10 row sets.
* Two triple columns omitting different rows: subtract their equations to force the two omitted-row coefficients equal. Pair-column graph has degrees 2,2 at those two rows and 1,1 at the others. A doubled component between high-degree rows plus isolated low-degree edge would give identical low-degree triples. Otherwise the pair graph is a path with the high-degree rows adjacent, forcing their coefficients opposite. Equality forces p=2 but then triple sums of three equal nonzero coefficients cannot vanish. No more five-vertex cases.

At six vertices every degree is two, so the row dual is a cubic multigraph on four names, loops forbidden; triple edges would duplicate two triples. Opposite edge multiplicities equal by cubic degree equations. The three opposite-pair multiplicities sum to 3 and are at most 2, leaving:
* (1,1,1): K4, not bipartite, so pair equations require characteristic 2. There are 6!/24=30 assignments of original vertex names to dual edges modulo automorphism.
* (2,1,0): alternating doubled/single 4-cycle, bipartite, valid every characteristic. Its automorphism group on row vertices is Klein four and independent exchanges of the two doubled pairs give factor4; total 16, hence 6!/16=45.
Thus binary contributes 75, odd characteristic contributes45 on each six-set. All cases exhibited admit nonzero relation as described. No coefficient rank lower than three by the three-row lemma.

Every chosen triple imposes one linear equation per coordinate of X, so the probability of a system of rank s is N^(−s). The moment formulas follow by summing over row sets; lower moments coincide, so only the fourth raw moment correction survives in the fourth cumulant, factor 4!.

## Replay
On six named vertices, enumerate all C(20,4)=4845 four-triple sets; Gaussian eliminate the 0/1 incidence matrix mod 2,3,5,7. 19,380 rank checks. Counts by union size 4/5/6: p2 0/90/75; p3 15/150/45; p5 and p7 0/90/45. Match theorem.

## Archive joins
- Kaczynski's tetrahedral Fano obstruction: four triples on six names have dual K4, precisely the binary-only Pasch term above. This is related to the [six-line tetrahedral obstruction](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/kaczynski_fano_six_line_tetrahedral_obstruction_20261212.md) but concerns rank, not two-colorability.
- [Hardy star/Pasch/Fano tournament tiling lift](https://github.com/eliottcassidy2000/math/blob/main/research/hardy-crypto-note-047-defect-star-tilings-pasch-fano-lift.md) attaches actual directed orientations to named triple defects; our p=2 30 Pasch count is an undirected four-row moment carrier.
- [Square-sum magic incidence in characteristic three](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session57_square_sum_magic_paths_20261025/character-graphs/THEOREM.md) isolates T=3c collapsing; here characteristic three alone creates the tetrahedron-face relation J−I and the three-leaf star.
- [Signed linear-clause cumulants](https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto171-linear-clause-signed-cycle-cumulants.md) has different exact fourth-order overlap carriers. Here dependence count is nonnegative, with a prime-sensitive fourth cumulant correction. No equivalence between the two models.

No zero-sum search algorithm, cryptographic implication or prime-run theorem.
