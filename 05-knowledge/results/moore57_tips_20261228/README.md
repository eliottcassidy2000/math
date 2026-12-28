# Degree 57 from the 53 retained branches

**OPEN.** I have neither an exterior passing the tests nor a proof that every exterior fails. The results below concern the completion of an arbitrary *given* exterior. They do not require an automorphism, an additive labeling, or a choice of hidden parallel classes unless explicitly indicated.

## Setup and inheritance

Fix a root. Retain 53 branches of 56 leaves, with a reciprocal perfect matching between each pair of branches, and require girth at least five in the resulting graph $L$. The missing graph $M$ joins leaves in distinct branches with no route of length one or two in $L$. Each point has four missing neighbors in each other branch. A restricted star is an induced $K_{1,5}$ in $M$ with at least three tips on a single branch. Write $\lambda,\mu$ for common-neighbor counts in $M$ on edges and nonedges, respectively.

* The [previous local theorem](../moore57_lines_20261228/STARS.md) says that $\lambda\le57$ and no restricted star are equivalent to completion. The mechanism is the unique identification of a 53-point line through each edge, then [forced coloring](../moore57_lines_20261228/COLOR.md) of all 224 lines.
* The hostile example is the single transposition between two groups in [the local model](../moore57_lines_20261228/STARS.md#why-the-three-tip-comparison-matters). Coverage survives, but two outside tips can select the same third-group slot and miss each other. The missing information is **which** contacts coincide. In the modular tests, a root exchange on the full graph also cannot be assumed on the exterior. Its quadratic error is exactly the missing matrix on contrasts.
* The useful extra data are the two punctured contact lists from [the single-board argument](../moore57_quadratic_tensors_20261125/LOCAL-LATIN.md), including the contacts **inside** the rows on which no shift is prescribed. The orbit calculation retains multiplicities and both signs of deviations. The connection with [retaining incidence through counting](../../../00-navigation/META-PATTERNS.md#retain-local-incidence-through-counting) is that summing first loses both the identity of a spoiled probe and the free-row constraints.

## Main results

1. **PROVED** in [PROBE.md](PROBE.md). With $R=4I+M$ the product of the two mod-71 factors for $U_L=54L+62I$ gives $-5R$ on branch contrasts. Compare two $E_7$ trees with the same six-vertex path. A common neighbor survives as a signed value $+2$ for all but six choices of the center branch. Any seven comparisons recover the exact common-neighbor set. A single entry above four in $(I+L)R$ forces at least 22 restricted stars under the edge bound. An eleven-node tree detects this excess.
2. **PROVED** in [CENTERS.md](CENTERS.md). Under the edge bound a failing exterior has at least **105 distinct star centers**, with at least 260 if two 53-cliques share an edge. Under $51\le\lambda\le57$ and $\mu\le12$ the bound is 1,908. An exact residual of eight constrains that endpoint. Under an additional four-contact bound the minimum is 2,627 and 75 known lines suffice for completion.
3. **PROVED** in [SMALL.md](SMALL.md). One can replace the edge bound by exclusion of an induced $K_9$ missing one edge. [WEAKER.md](WEAKER.md) gives the density identity and an alternative proof with a larger forbidden graph. [ANCHORS.md](ANCHORS.md) gives a separate exact test using just the 224 missing edges between **one pair** of branches. It explains why linear feasibility with the stated inequalities forces binary answers.
4. **PROVED with FINITE-EXACT inequalities** in [SHIFTS.md](SHIFTS.md). If just 50 of the 52 supplied rows on a single board, including the identity, are translations under a common cyclic labeling of all 56 slots, completion is impossible. The same holds for the listed thresholds at smaller moduli. Modulo seven a single Fano pattern remains. [OVERLAP.md](OVERLAP.md) forces at least 672 units in the exterior four-step count for that pattern and gives a conservation law across all 395,010 quartets.
5. **PROVED with FINITE-EXACT profiles** in [WALKS.md](WALKS.md). At a point the exterior pentagon count must be $61\,296+e_x$, where $0\le e_x\le9$ and $\sum e_x=672$. The next count $q_x$ is also observable. [GAP.md](GAP.md) excludes the entire range $1\le\sum q_x\le71$, with a sharp gap on cubic covers alone. [SPECTRUM.md](SPECTRUM.md) and [TWELVE.md](TWELVE.md) give independent support tests on the retained graph.

## Obtaining a witness

Use `diagnose(tables)` in [diagnose.py](diagnose.py) with the [previous decoder format](../moore57_lines_20261228/README.md#decoder-and-checks). Each key `(i,j)` with $0\le i<j<53$ gives the list of images of the 56 slots from $i$ to $j$. Point indices are $56i+a$ for slot $a$ in branch $i$. Malformed tables or girth violations raise an exception. For a valid exterior the result is one of the following.

* `("edge", x, z, witnesses)` names an edge with 58 distinct common neighbors.
* `("star", x, tips)` gives five independent neighbors, at least three from one branch.
* `("complete", all_tables)` returns all 1,596 permutations after the full short-route test.

The paired option evaluates the $+2$ masks by cancellation using the known binary entries. It need not materialize trees. Set `paired=False` for direct intersections. The search for star centers uses the first seven branches. Passing that search under the edge bound justifies applying the one-pair filter and uncolored reconstruction.

The [diagnostic controls](check_diagnose.out) detect the two types of tip failure in local models and recover 224 prescribed lines from each of three anchor pairs in a 2,968-point incidence example. The latter has no supplied girth-five exterior. The scaled three-mask test with two missing branches recovers all common-neighbor sets on 126,000 edges over 1,050 Hoffman–Singleton charts. These controls do not constitute a degree-57 positive example.

## Reproduce

Use Python 3.10 or later, the referenced repository helpers and C++17 with assertions enabled. From this directory run

```sh
set -e
work=$(mktemp -d)
for f in check_*.py
do
    python3 -B "$f" > "$work/output"
    diff -u "${f%.py}.out" "$work/output"
done
c++ -std=c++17 -O3 -Wall -Wextra -fsanitize=undefined -fno-sanitize-recover=all check_shifts.cpp -o "$work/shifts"
"$work/shifts" > "$work/output"
diff -u check_shifts.out "$work/output"
```

The proofs and finite checks stop short of a universal obstruction. In particular, the exchange formulas read existing common witnesses. They do not imply that a contradictory witness must be present. The cyclic-board test needs common shifts, which an arbitrary nonlinear system of matching tables need not admit.
