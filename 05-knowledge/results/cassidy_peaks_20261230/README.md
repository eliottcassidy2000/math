# Single disk peaks and the two lists of 46

**OPEN.** Hardy's circle conjecture and the existence of a degree-57 Moore graph. The results below are mathematical reductions, estimates and necessary conditions. No implication between the two existence or growth problems has been established.

## The individual peak

Start with [the unweighted test](UNWEIGHTED.md). For each sufficiently large integer $j$ one can sample two lists of squarefree numbers on disjoint split primes without inspecting the signs. Keep the lists fixed across all integer rows $j^7/16\le h\le2j^{11}$. Put $X=j^{11}/h$ and read the labels $m\in(X,2X]$ by
$$
 b(jhm)=
 \begin{cases}
  +1 &\lfloor\sqrt{16jhm}\rfloor\equiv0,3\pmod4,\\
  -1 &\text{otherwise}.
 \end{cases}
$$
**PROVED equivalence.** Almost surely, eventually each list has at most $20\sqrt X$ labels in each row. Hardy is equivalent to a one-sided upper bound $O_\epsilon(j^\epsilon\sqrt X)$ on agreements minus disagreements across the two lists. In fact a polynomially high band peak forces many tables to have a row where **all** the lists have a large excess in the same direction. Establishing the upper bound remains the central problem.

The proof has three parts.

1. [INTEGER](INTEGER.md) gives the first harmonic extraction. Moving a factor $d$ from $m$ to $h$ keeps both $jhm$ and the table fixed. For the weighted table at a maximal row, the restriction to coprime labels preserves at least 41% of the squared signal. The factor at 5 alone breaks this particular absolute estimate, so the retained split primes start at 13.
2. [ALIGNED](ALIGNED.md) applies the [positive prime comparison](../../../research/torus-hardy-positive.md) to individual sites. In a centered power each factor must involve at least one marked prime. Charging that occurrence before completing the Euler product gives a bound uniform over the whole table. For the smooth disk, sparse sums with disjoint labels recover the complex peak at the same radius and width, up to relative $o(1)$ at a power-sized local maximum among integer dilates. At a general site the error depends on that local maximum. The selections can vary with the cap.
3. [UNWEIGHTED](UNWEIGHTED.md) splits the exponent $3/4$ as $1/4+1/2$ and uses one random decision per label for all rows. The extra sampling noise is at most $O(\sqrt{\log j})$ in the normalized sum. A large conditional mean survives in all lists. The selection rule also admits an expensive deterministic finite version. A [second sampling rule](UNWEIGHTED.md#one-allocation-with-private-primes-even-across-scale-ranges) gives nearly $\log j$ lists and never reuses a prime across different ranges of tables.

[MOMENT](MOMENT.md) transfers the [refined 6.3348 count](../../../research/torus-hardy-mirrors.md) through sign discontinuities and Euler restrictions. It bounds the number of high weighted scores while still permitting isolated exceptions. The earlier [integer perturbation](../cassidy_concentration_20261229/INTEGER.md) is the hostile example for arguments using only support and coefficient sizes. The sharper test retains the complete Gaussian weight before prime selection.

Two complementary arguments track the same $r_2$ in both domains at fixed $t\sqrt M$.

* [INDIVIDUAL](INDIVIDUAL.md) gives a two-index criterion with a squarefree spectral label and a coprime fourth-power-free physical label. For weighted maxima at $t=M^{41/40}$ above $M^{1/240}$ by a power one may require the whole product squarefree.
* [SINGLE](SINGLE.md) treats many labels. At saturation $M^{1/80+o(1)}$ on that scale, a one-sided record up to subpowers forces a mixed sum with squarefree product across 159 spectral and one physical label, with only subpower changes of width. The conclusion depends on the record hypothesis.

## The 53 retained branches

Fix the labeled tree, the four erased branches, their internal matchings and their incidence to the exterior. For two distinct completions of that data, $D$ is the number of old undirected exterior edges removed, counted once.

| Conditional conclusion | Previous | Here |
|---|---:|---:|
| Minimum necessary $D$ | 8,400 | **8,600** |
| Minimum necessary $D$ if every site loses at most six | 8,707 | **8,799** |
| Readings that must change with that degree cap, simultaneously across all charts of one reference | 2,364 | **2,667** |
| Pairs of a forced 46-contact matching changing readings at both ends with that cap | — | **at least 37** |

[The simultaneous repair proof](FORTYSIX.md) records which end of a removed edge pays for its replacement. At a site losing five neighbors, the five maps from its 47 unchanged contacts must give distinct values at each contact when all five other endpoints lose six. [The angular proof](OVERLAP.md) runs this argument backwards. Good repairs prescribe losses at a leaf and prevent their reuse as gains at other leaves. Histograms can coincide accidentally, so the proof counts the actual overlap of the remaining sites instead of assuming independent comparisons.

[Cassidy's constant](../../../research/torus-cassidy-constant.md) gives a bounded-gap return sequence for testing the circle. Its calibrated angle decodes exact shell histograms on the graph. The angular placement is chosen for one reference graph and all its chart identifications. The unmeasured edge bounds are independent of the placement. The numerical agreement of the ball population with $53\cdot56$ supplies a labeling, with no assumption of a geometric embedding.

## Reproduction

**FINITE-EXACT.** From this directory run

```sh
for file in binary check46 overlap
do
    python3 -B "$file.py" | diff -u "$file.out" - || exit 1
done
```

[The sign checker](binary.py) bounds a convergent prime product and examines all rows at $j=1,2$ before the optional return filter. [The repair checker](check46.py) tests necessary inequalities on integer parameters. [The placement checker](overlap.py) sums joint failure bounds with rational arithmetic. The infinite estimates and the sampling theorem use the written arguments. The scripts do not search a universe of completed Moore graphs or prove cancellation in the remaining signs.
