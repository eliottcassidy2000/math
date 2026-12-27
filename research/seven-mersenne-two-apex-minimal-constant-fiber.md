# The ten-site seven-times-Mersenne founder is minimal in the two-apex constant-fiber grammar

Fix two named apices a→b, an increasing transitive spine with contact letters 0,1,2,3 (bits say whether a and b beat that site), and one marked spine site. Replace the mark by a transitive fiber of size t≥1. The target is H_t=7(2^(t+s)−1) for some fixed integer s, eventually in t. This is a classification at the first successful founder size within this grammar, not unrestricted tournament minimality.

## Three small evaluations decide the rail

Collapse maximal consecutive fiber runs. If c_j counts the resulting Hamilton words with j occurrences of the mark, then H_t=Σ_j c_j j!S(t,j). Each run contains increasing spine vertices, so filling a collapsed word amounts to an onto assignment of the t sites to its j ordered runs. Each excursion between two runs must leave for a vertex after the mark and return from one before it if it uses only exterior spine vertices. That is impossible on the increasing spine, so each excursion uses at least one distinct apex. Thus j≤3. In particular,
```text
c1 = H1,    c2 = (H2−H1)/2,    6c3 = H3−3H2+2H1.
```
The rail exists exactly when c3=0, c2=7·2^s, and c1=2c2−7. With c2 positive and integral, s≥0. For arbitrary input boundaries, each short evaluation takes O(L) integer additions, for spine length L, via the [three-state run scan](https://github.com/eliottcassidy2000/math/blob/8cee698bef04fc16aaa94e73dcb1b3ed0989099c/research/periodic-tournament-apex-jordan-bounds-all-orders.md): at most two apex orders, seven nonempty-slot patterns and 27 states per pattern. This is not a search through all possible boundaries for the input board.

## Exact census and witness

Exhaust all 4^L words for L=1,…,8. Keep a word only when H1 is of the form 7(2^q−1), q≥1; H1 is independent of the chosen mark. For each remaining mark, duplicate the corresponding contact letter to evaluate H2; only marks with c2 positive and of the required form and c1=2c2−7 need the third evaluation.

| Spine length L | Words passing H1 | Marked sites checked at H2 | Passing H2 | Exact rails |
|---:|---:|---:|---:|---:|
| 1–4 | 0 | 0 | 0 | 0 |
| 5 | 28 | 140 | 0 | 0 |
| 6 | 96 | 576 | 0 | 0 |
| 7 | 202 | 1414 | 0 | 0 |
| 8 | 418 | 3344 | 2 | 2 |

The two successful marked words are (10030301, last) and (13030331, first), with each digit a separate letter. They exchange under full converse, spine reversal and swapping the two apex labels. Both have (H1,H2,H3)=(441,889,1785), so c2=224 and H_t=7(2^(t+5)−1). The first word is the peer's strong witness with out-neighbor masks [678,160,1018,1011,995,960,899,768,515,2] and mark 9 using zero-based indices. Independently, a literal arc-subset path DP gives 441,889,1785,3577,7161 at t=1,…,5; reachability from every vertex verifies strength. All larger fibers preserve strength since the marked vertex lies on a directed cycle and each clone has the same exterior arcs. This checks existence separately from the finite minimality census.

## Replay details

For each of the two apex permutations, try each of the seven nonempty patterns of occupied slots. Skip an empty middle slot when the apex order runs against the apex arc. Encode the retained slots by levels 0 unseen, 1 active, 2 closed, starting from the all-zero tuple. For each contact letter x and each unclosed slot j, an unseen slot can take x only if the preceding apex beats x (or j is first); an active slot takes x unconditionally. Add its old count to the state with that slot active; also add it to the state with that slot closed if x beats the succeeding apex (or j is last). All other slots retain their values. Sum all-closed counts after the last site. This counts paths directly because the positions of the two apices and the first and last sites of their runs are unique. Use arbitrary integers; machine integers are more than sufficient for the displayed lengths, since 2·3^(L+2) is an upper bound even for the triple-fiber boards.

Archive links: [path-cover module substitution](https://github.com/eliottcassidy2000/math/blob/a65e152f029df8e27e130df5f88d19cc7e73f83a/research/tournament-module-exact-universal-weighted-path-cover-profile.md), [guarded-root matching and quotient readers](https://github.com/eliottcassidy2000/math/blob/a65e152f029df8e27e130df5f88d19cc7e73f83a/05-knowledge/results/chanpak_construction_survey_20261130/FIBER.md), [falling-factorial transform](https://github.com/eliottcassidy2000/math/blob/a65e152f029df8e27e130df5f88d19cc7e73f83a/01-canon/theorems/THM-3166-falling-factorial-order-join-path-colour-transform.md).
