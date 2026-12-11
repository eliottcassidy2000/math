# Six of the 56 parents of Snaky’s nineteen forks force a win

Use ordinary Maker–Breaker Snaky on the infinite square lattice: all rotations, reflections and translations of the six-cell target are allowed. Give Maker $k$ named cells, no earlier Breaker stones, and let **Breaker move next**. Which positions guarantee a completed Snaky by the time Maker has placed seven stones in total? Prior work classified 19 six-stone fork shapes. Keeping the cell names through adversarial replies gives a small complete answer at every earlier layer. [The target and the original 19-fork census](../snaky_ordered_words_and_fork_cards_20261207/README.md)

**PROVED by finite exhaustion on a justified finite support.** Up to translations and square symmetries, the counts are

| Maker stones now | Candidate types after deleting one cell from the next winning layer | Types forcing completion by seven |
|---:|---:|---:|
| 6, before completion | the original 19 two-threat types | 19 |
| 5 | 56 | 6 |
| 4 | 18 | 2 |
| 3 | 4 | 0 |

At four stones the two winning types are four consecutive cells in a line and $\{(0,0),(0,1),(1,2),(1,3)\}$. The six five-stone winners below use slash-separated rows, with filled cells marked `#`. A pre-existing one-cell threat means Breaker has a forced first reply.

| Five-stone shape | Number of pre-existing one-cell threats |
|---|---:|
| `#####` | 0 |
| `#./#./##/.#` | 1 |
| `#./#./#./.#/.#` | 1 |
| `#.../.###/#...` | 0 |
| `#./.#/.#/.#/#.` | 0 |
| `#../.#./.#./.#./..#` | 0 |

It follows that Maker cannot guarantee a Snaky by the seventh Maker move from the empty board: after three Maker moves even removing all previously played Breaker stones gives an insufficient position. The new information is the classification of *every* four- and five-stone position for this deadline. The current race concerns much stronger strategies from the empty board. [Snaky proof leaderboard](https://bigospeedrun.com/other/snaky)

**Why the backward step is complete.** Two distinct copies of Snaky meet in at most four cells (anchor one target and enumerate the eight orientations and all offsets meeting it). A nonterminal six-stone position wins in one remaining Maker move against Breaker first iff it has at least two different one-cell threats. The two generating targets must share four Maker cells, and Maker must own one of the other two cells of each target. Their missing cells are distinct. This is the original 19-type construction. For a five-stone position Breaker can block its at most one existing immediate threat. Any strategy that survives this response must extend to a six-stone fork. Thus the deletion shadow of the 19 types contains every five-stone winner. At earlier layers, a winning extension must also win with all earlier blockers removed, by monotonicity. This justifies deleting one cell only from the next winning layer when generating candidates. For a general $s$-cell target with maximum pair intersection $s-2$, the same overlap argument describes all nonterminal $s$-stone, one-turn forks.

**The two-turn test.** For five Maker cells and an arbitrary set of earlier blockers, discard blocked targets and take the unfilled residuals of size one and two. After the next Breaker reply, a surviving singleton wins immediately. When no singleton survives, regard each residual pair as an edge on its two named cells. Maker can guarantee completion on the following turn exactly when the graph has a vertex of degree at least two. Playing that vertex creates two distinct winning moves; if every degree is at most one, Breaker can cover the only threat created. Edges from repeated geometric descriptions are deduplicated.

The lower layers use the actual quantifiers. For each Breaker reply there must be a legal extension to a next-layer template that still wins *with that blocker retained*. At five stones only residual cells can influence the game within the deadline. At earlier layers the active set is the union, over viable oriented extensions, of the extension move and its active cells. Every reply outside this union has the effect of a pass, always available on the infinite board. This inductive construction also makes the exact finite check valid against arbitrarily distant replies. A count of templates alone would give different answers: fifty of the 56 five-cell parents fail.

Run `python3 snaky_cards.py` in this directory. It enumerates all meeting placements, their complete deletion shadows and legal replies up to square symmetries. These are actual Maker–Breaker turns. The separate mod-19 transport calculation concerns marked nonbacktracking walks. [Group-valued walk](SNAKY.md)
