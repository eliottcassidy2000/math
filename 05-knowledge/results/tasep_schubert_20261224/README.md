# Schubert multiplicities for ring TASEP

[Forbidden subsequences](INHERIT.md) · [All-size path criterion](DIAMOND.md) · [Asymptotic count](COUNT.md) · [Two returns](R2.md) · [Detailed reading of both manuscripts](READING.md) · [Two inverse descents](TWO.md) · [Three or more](THREE.md) · [Growth](MAXIMUM.md) · [Tournament recovery](OBSERVER.md) · [Mixtures](MOMENT.md)

**CITED inputs.** Colin Defant, [arXiv 2612.35056v1](https://arxiv.org/abs/2612.35056v1), proves Schubert positivity of the reduced weight $F_w=\psi_w/\eta_w$. Christopher D. Long, [Hexagon 2612.06708v1](https://hexagonmath.org/pdf/2612.06708v1), gives a positive grading and settles Defant's two-alphabet Conjecture 6.1. Defant's one-alphabet **Question 6.2** is the starting point here. The [reading guide](READING.md) identifies the exact versions, notation, proofs, and limits of the imports.

**Evidence.** PROVED below means a mathematical argument in these research notes with cited inputs. These are self-checked arguments with separate finite tests. They have no independent certification, Lean verification, canonical theorem numbers, or literature-wide priority claim. The results concern the quotient by the largest product of jump rates. For ungraded statements specialize Long's parameter to $q=1$.

## The answer obtained for one alphabet

Rotate the state so $w_1=1$ and put $L=\operatorname{des}(w^{-1})$. Write
$$
 F_w(q)\big|_{u=0}=\sum_\sigma c^w_{\sigma,\mathrm{id}}(q)\mathfrak S_\sigma(x).
$$
There are two ways a coefficient can exceed one at $q=1$. Several contributions can have the same grade, or contributions can land in different grades. The first occurs already at two inverse descents. The second occurs **if and only if $L\ge3$**.

| Inverse descents | Multiplicity-free at $q=1$ | What the grading sees |
|---|---|---|
| 0 or 1 | Always, by Long Theorem 2 | Only grade zero |
| 2 | Exactly when the ternary word has no [diamond](DIAMOND.md#the-rule), equivalently when it avoids a [finite family of subsequences](INHERIT.md) | Every individual coefficient is $c q^b$. The integer $c$ can be arbitrarily large. |
| 3 or more | Never | [One explicit index](THREE.md) has at least $L-1$ consecutive grades. |

**The structural rule in the middle row.** Cut the list of values at each inverse descent, then replace entries of $w$ by their block numbers 0, 1, 2. For example $14237568$ becomes $01002112$. The [graph criterion](DIAMOND.md) forbids two distinct paths with identical starting and ending permutations. Each edge is given by a list of swaps. This works for every input, without a search for signed cancellations. The graph can be large.

**The insertion theorem.** Every exceptional word stays exceptional after inserting arbitrary letters after its initial 0. The [proof](INHERIT.md) uses stack order for a 0, a Pieri cut for a 1 and a [simultaneous change of several records](INSERT.md) for a 2. In fact the largest coefficient cannot decrease. Thus a finite list of minimal forbidden subsequences exists across all sizes. The [182 words through length 12](diamond.out) give unconditional obstructions for larger inputs. The complete list and its maximum length are **OPEN**. Five runs of 2s after erasing 1s [always suffice for failure](INHERIT.md#a-sharp-shortcut-using-runs), and four need not.

If there are exactly two 2s, write the word $P2Q2R$. The [closed criterion](R2.md) is particularly short. A repetition occurs exactly when $QR$ has at least two 1s, $P$ contains $0100$ as a subsequence, and either $|Q|\ge2$ or $P$ contains $0100100$ as a subsequence.

Run `python3 -B classify.py 1 4 2 3 7 5 6 8` in this directory to classify a permutation. The [checker](classify.py) rotates it, tests the proved shortcuts, and uses the full path criterion when needed. Run `python3 -B diamond.py 01002112` to display both paths for the example.

For example, $13524$ has one-alphabet expansion $\mathfrak S_{164325}+q\mathfrak S_{25431}$. The coefficient at the code $(1,5,6,6,2,2,1,0,0,0)$ for $14237568$ is $2q^2$. At $15432$ Long gives $q+q^2$ at index $2753146$. These examples separate the three possible behaviours.

## How common is multiplicity-freeness?

**PROVED with a finite upper-bound certificate.** Among all cyclic representatives beginning with 1 the number with multiplicity-free reduced one-alphabet weights is
$$
 M_n=\frac{n^2 2^n}{16}+O(n2^n).
$$
The same leading term holds at exactly two inverse descents. Every valid ternary word avoiding $0022$ as a subsequence is multiplicity-free. This one family accounts for a fraction $1-O(1/n)$ of all successes. [The proof](COUNT.md) combines a single-column Pieri calculation with a 298-state count based on the known obstructions.

## Exact enumeration

**FINITE-EXACT.** All cyclic representatives starting at 1 with $L=2$, via the [ternary graph](diamond.out) through twelve and the [signed height recurrence](two.out) through ten. The middle columns count states according to the largest one-alphabet coefficient. The last column includes **all** inverse descent counts using the theorem and the $2^{n-1}-(n-1)$ states with at most one inverse descent. The largest coefficient through twelve is six.

| $n$ | $L=2$ states | Max 1 | Max 2 | Max 3 | Max 4 | Max 5 | Max 6 | Minimal exceptions | All multiplicity-free states |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 6 |
| 5 | 11 | 11 | 0 | 0 | 0 | 0 | 0 | 0 | 23 |
| 6 | 66 | 66 | 0 | 0 | 0 | 0 | 0 | 0 | 93 |
| 7 | 302 | 302 | 0 | 0 | 0 | 0 | 0 | 0 | 360 |
| 8 | 1,191 | 1,185 | 6 | 0 | 0 | 0 | 0 | 6 | 1,306 |
| 9 | 4,293 | 4,169 | 124 | 0 | 0 | 0 | 0 | 34 | 4,417 |
| 10 | 14,608 | 13,365 | 1,240 | 3 | 0 | 0 | 0 | 60 | 13,868 |
| 11 | 47,840 | 39,475 | 8,049 | 313 | 3 | 0 | 0 | 52 | 40,489 |
| 12 | 152,637 | 108,753 | 38,308 | 5,008 | 507 | 49 | 12 | 30 | 110,790 |

The number with exactly one inverse descent equals the number of permutations of $n-1$ letters with one descent, by deleting the initial 1 and inverting. Choose the subset in the first increasing run and exclude the $n$ choices that yield the identity. Add back one identity to obtain the formula above. The [full output summary](two.out) records all six exceptional states at eight and representative witnesses at nine and ten. At ten the three states reaching three are
$(1,7,4,2,3,8,5,6,9,10)$,
$(1,7,2,4,3,8,5,6,9,10)$ and
$(1,8,2,5,3,4,9,6,7,10)$.
Their four coefficients of size three were separately tested by [signed extraction](check_two.py).

## How large can multiplicities be?

**PROVED in the linked notes.** Each maximum below has the same order of growth if we take the largest coefficient in any one grade instead of evaluating at $q=1$.

* **One alphabet.** The [binomial family](TWO.md#a-binomial-family-through-the-first-exception) passes through Defant's eight-particle exception. It realizes every integer $k\ge2$ on $4k$ particles with exactly two inverse descents. With a fixed number $r\ge2$ of returned letters at two descents, the maximum is $2^{\Theta_r(n)}$. With just one returned letter all multiplicities are at most one.
* **One alphabet with arbitrary returns.** The [two-block construction](TWO.md#every-littlewoodrichardson-coefficient-in-one-alphabet) realizes any ordinary Littlewood–Richardson coefficient $c_{\lambda\mu}^{\theta}$ within the $D^r$ rectangle as $q^{|\theta|}c_{\lambda\mu}^{\theta}$ on $n\ge 5r+3D$ particles. Together with the [tableau lower bound](GRAM.md#many-tableaux-in-a-single-grade) and the multiline queue upper bound, the maximum is $2^{\Theta(n^2)}$ even with exactly two inverse descents. This also holds for each fixed $L\ge2$.
* **Two alphabets.** A [matrix of graded scalar products](GRAM.md) has entries $\sum_{\alpha,\beta}q^{|\beta|}c^P_{\alpha\beta}c^Q_{\alpha\beta}$ for partitions $P,Q$ of the same size. Its diagonal supplies large single-grade coefficients. The [degree optimization and counting proof](MAXIMUM.md) yields $2^{\Theta(Ln^2)}$ uniformly for $2\le L\le n-2$. Without a descent restriction, the base-two logarithm of the maximum is $\binom n3+O(n^2\log n)$. Exact maxima and leading constants at fixed $L\ge2$ remain **OPEN**.

## Where the session history mattered

| Earlier work | Preserved object and new consequence | Boundary |
|---|---|---|
| [THM-2048, LRC integer occupancy](../../../01-canon/theorems/THM-2048-fiber-quantization-tax-for-lrc-discrepancy.md), [THM-2680, labelled clock paths](../../../01-canon/theorems/THM-2680-dilation-reversed-two-edge-clock-fibre-products-and-source-drift-boundary.md) | [Two distinct paths with shared endpoints](DIAMOND.md#why-test-this-particular-configuration) detect a repeated coefficient. The same letter matching transports both paths through a 2 insertion. | A pair of different swap orders inside a single cut counts only once. The connection uses labelled counting and imposes no conclusion on LRC(14). |
| [March S67h](../../../04-computation/tasep_tournament_bridge.py), [S270](../../../04-computation/heap_tournament_bridge_s270.py) | The useful objects are labelled permutations and reduced words. The [leading exponent](OBSERVER.md) in the reduced TASEP weight recovers the rotation counts. The [triangular array](MAXIMUM.md#bounding-the-combined-size-of-the-schubert-basis-at-ones) bounds the total mass of the Schubert basis. | RSK shape alone loses the order. A common staircase does not make tournament paths linear extensions of a poset. |
| [Session 58](../session58_hourglass_complement_geometry_20261025/observer-profile-algebra/THEOREM.md), [Session 59](../session59_f1_geometry_and_information_20261025/signed-flags/THEOREM.md) | Squared forward-minus-backward edge counts, retained in a labelled TASEP polynomial, recover a tournament up to converse. For mixtures, [the sharp moment orders](MOMENT.md) are $\lfloor\binom N2/2\rfloor$ with fixed labels and $\lfloor(N-1)^2/4\rfloor$ for unlabelled laws with one shared random labelling per draw. | Independently relabelling each factor loses the common order. These thresholds concern the new observation. The earlier graph-pair experiment has different data. |
| [Session 58, §§3–6](../session58_hourglass_complement_geometry_20261025/observer-profile-algebra/THEOREM.md) | Its odd-$r$ connected obstruction is first distinguished at moment $r+1$. At six vertices the two explicit laws first differ at order four, by exactly $4/15$ in the [displayed contrast](MOMENT.md#a-sharp-result-on-the-actual-session-58-obstruction). | Distinguishing those two laws requires fewer moments than identifying every law. |
| [December exclusion tape](../../../research/kaczynski-repunit-square-reopening-tasep-all-lengths.md) | The ring and direction survive projecting labels to a threshold at equal rates. An adjacent ascent across the threshold swaps a binary pair in one direction, and swaps within a class disappear. | The tape has an imposed cursor and waiting rule. At generic rates even the projected jump rate depends on the hidden label pair. No stationary Schubert formula for that tape follows. |

The working questions were single-grade support, fixed return count, maximal mass, labelled recovery and correlated observations. The most useful [research cards](../../../00-navigation/META-PATTERNS.md) were “Restore a collapsed grading before transporting moments” and “Compose witness fibres before taking their scalar shadow”. The same caution applies at both ends. The trace needs the same Schubert index on both sides, and each mixed moment needs the same labelled tournament in every factor.

## Reproduction and remaining work

Use Python 3.10 or later in this directory, with no third-party packages. Run without optimization so that the exact comparison checks are enabled. The two large censuses can each take several minutes.

| Command | Output and coverage |
|---|---|
| `python3 -B diamond.py --census 12` | [Path counts and minimal words](diamond.out), every two-descent state through twelve, entire signed tables compared through eight |
| `python3 -B check_inherit.py 9` | [0 and 1 insertions](check_inherit.out) for every coefficient through source size nine and the five-run shortcut |
| `python3 -B check_growth.py` | [Finite bound for the counting theorem](check_growth.out) and all 0022 avoiders through nine |
| `python3 -B check_insert.py 9` | [2 insertions](check_insert.out) for every coefficient through source size nine |
| `python3 -B verify_edges.py 9` | [Local path lifts](verify_edges.out) for the same 2 insertions |
| `python3 -B two.py` | [Census](two.out), every two-descent class through ten, $13524$ and 14 binomial instances |
| `python3 -B check_two.py` | [Constant terms](check_two.out), all eligible indices through five, all predicted nonzeros at six, all repeats at eight and all four coefficients of size three at ten. Uses the transition formula with leading-degree pruning, also compared with direct monomial expansion through six. |
| `python3 -B check_three.py` | [Higher descents](check_three.out), direct constant term of the chosen witness on all 388 qualifying states through seven |
| `python3 -B check_lr.py` | [Littlewood–Richardson examples](check_lr.out), four direct tests at 16 and 24 particles including a zero and $2q^6$ |
| `python3 -B check_degree.py` | [Degree and distinct index checks](check_degree.out), all rotation classes through nine, computed from the clockwise rate divisor |
| `python3 -B check_history.py` | [Order recovery and shared moments](check_history.out), all tournaments through six modulo converse, all relabellings of the two explicit laws, cyclic swap schedules through 64 |

[SHA-256 manifest](SHA256SUMS) pins the scripts and exact outputs. The [proof for three or more descents](https://github.com/eliottcassidy2000/math/commit/cd44c6a885) and [first coefficient and growth proofs](https://github.com/eliottcassidy2000/math/commit/baff5157cd) are separate from the finite comparisons.

**Next decisive problems.** Bound the length of a minimal forbidden subsequence or classify the remaining avoiders by their at most four runs of 2s in the 0–2 projection. For the original unlabelled tournament experiment the outstanding question is which of the order contrasts survive after forgetting labels. The sharp mixed-moment theorem alone cannot answer it.
