# Local exchanges and four erased branches at Moore degree 57

**OPEN.** The task that remains is to construct or exclude a system of 53 branches passing the clique test below. The results here reduce the search and prove conditional structure for every exact score. They do not establish that a chart attains 154336.

## The exterior alone

Take 53 branches of 56 leaves, with one perfect matching between every two branches. The graph on these leaves must have no triangles or squares. Join two leaves in different branches in a second graph $M$ when neither a direct nor a two-step route exists between them in the first graph. Every leaf has four such missing destinations in each other branch.

[**Four-branch recovery**](EXTERIOR.md) proves the following equivalence. A degree-57 Moore graph exists exactly when some such system has an edge partition of $M$ into 224 cliques of size 53, split into four classes each covering the leaves once. Both the cliques and the classes can be recovered by common-neighbor counts. The separation thresholds are 50 versus 10 for cliques and 54 versus 12 for classes. This gives an executable decision for a proposed exterior without searching through chart choices.

The main issue is whether the inferred six internal tables have to be binary. The exterior equation first produces a real matrix. Its smallest entry is at least $-3/44$. Consequently each row summing to one contains a coefficient large enough to force its entire column support. The diagonal equation restores the otherwise lost branch constants. All six tables are recovered by set containment.

* [`exterior.py`](exterior.py) provides `extend(57, 4, tables)` on the 1,378 exterior permutations. Its answer is unique up to naming the erased branches and their slots. A prescribed chart still has to agree with that answer. [All 1,050 degree-seven controls](check_exterior.out) recovered both hidden branches.
* In the opposite direction [**262 determining tables**](REQUESTS.md) improves [272](../moore57_exact_20261227/COUNT.md) for any fixed legal chart. For each genuine solution some 262 or fewer additional table positions and values force the other 1,116 or more. Their locations can depend on the solution. [`local_decode.py`](local_decode.py) provides `complete(57, tables)` for this partial input. It uses all settled midpoint demands simultaneously. On both known [hostile charts](../moore57_six_20261227/README.md) the four initial branches alone still leave it stalled. The new decoder recovered every one of [10,500 degree-seven samples](check_local_decode.out) with two marked stars plus one table.

## Local conjugation in the changing Fibonacci coordinate

The [previous rank obstruction](../moore57_exact_20261227/ROOTS.md) limits how far a single global exchange can succeed. [**Local exchange**](EXCHANGE.md) determines exactly when a product of disjoint slot swaps carries a particular vector from the 14-space to the 56-space. The pair-difference compression has diagonal one and off-diagonal entries of magnitudes zero, one or two. Two swaps detect a single contact. The first forest giving a nonzero integer determinant killed by 71 is $E_7$, obtained by attaching one leaf at the center of a six-path.

$$
             \det(I+2A(E_7))=13-4\cdot21=-71 .
$$

The null vector gives a specific direction to exchange. Two trees sharing the six-path cancel all but one transported difference. With the linear mixed equations these exchanges certify the entire Moore equation. A separate two-swap test works without the mixed assumption. Both require actual eigenvectors, since a singular compression alone need not satisfy the quadratic.

The [four-path test](FOREST.md) detects the other side of the question. A weighted boundary readout vanishes on the 56-space and is onto on the 14-space. Requiring one function to pass all the zero tests forces a fifth-step sign along a repeated quadrilateral. On five or more branches the common kernel is exactly the alternating functions on bipartite components.

## Related questions

* [**Triangular factorials**](HEIGHT.md). Taking the product inequality in [Hotta's preprint, Proposition 4.2](https://hexagonmath.org/pdf/2612.02559v1#page=7) as a cited input, the last passing factorial index is 5,956. A [separate conditional proof](TRIANGULAR.md) under Baker's explicit $abc$ conjecture brings the upper screen to 47. The [independent modular sieve](check_triangular.out) through $2^{25}$ leaves only factorial values $1,6,120$. The identities $5!+1=11^2$ and $7!+1=71^2$ explain the numerical overlap with the two moduli. Only $5!=T_{15}$ is triangular in that pair. The power-of-two tower comparison and a separate Pell restriction are in the proof.
* [**Chan–Pak via the metagraph**](METAGRAPH.md). Source padding preserves the spectrum across size parity. The forbidden values 7 and 21 instead demand opposite parities of the odd-cycle count. The two families of determinant tests use flags and the orientation of one-comparison reversals. No Hamiltonian-path totals at tiling nodes were computed. All-order coverage is open. For a directed pentagon the shortest legal triangle schedules form $C_6,C_8,C_{10}$ and contract to Mac Lane's pentagon when commuting steps are identified.
* [**Forest repair, contraction and records**](FOREST.md). The square-sum graph through 12 has determinant $9240$ for $I+L$. Multiplication by $\tau(12)=6$ gives $55440=11\cdot5040$. The original and repaired 15-vertex forests have 12 edges. Treating the line graph as a one-dimensional complex and quotienting out the branching indicators gives the proposed entropy formula. This is an explicit modeling choice. The normalized Monster to Baby Monster order ratio supplies the six-path. Its remaining block sizes do not force the other shapes. The record $293318625600$ is highly composite with 5,040 divisors and fails superabundance.

## Reproduction and scope

Use Python 3.10 or later and a C++17 compiler. The checks use standard libraries and earlier repository helpers. The mathematical results are written proofs with finite arithmetic checks. No proof-assistant verification of this session is claimed.

~~~sh
set -eu
d=$(mktemp -d)
for f in check_*.py
do
    python3 -B "$f" > "$d/replay"
    diff -u "${f%.py}.out" "$d/replay"
done
~~~

The [local incidence principle](../../../00-navigation/META-PATTERNS.md#retain-local-incidence-through-counting) is used in three places. The table budget keeps each marked witness, the reconstruction keeps the owners of whole column supports, and the switching theorem retains the order of commuting steps until the final contraction. Matching counts alone do not supply common witnesses.
