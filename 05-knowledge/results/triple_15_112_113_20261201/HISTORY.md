# Searching the historical objects as well as the current files

The primary comparison revision is `ce1a6599dda77fb95e06a0f03311298d54882931`. The [uniform snapshot census](SEARCH.md) compares this exact tree with all the other pinned repositories. This second search examines earlier contents reachable from the primary revision. It uses the complete commit ancestry available from the older local math clone together with the Git objects of the newer clone. There are 31,745 reachable commits. Each distinct eligible file version is read once by Git object ID, including contents since changed or deleted. Historical versions and current paths are different units of count.

The [scanner](history_scan.py) accepts a repository, revision, and output JSON path. If commits and blobs are spread across local clones, pass the other object directory using `--alternates`. A self-contained clone needs just the following command, from this note's directory.

```sh
python3 history_scan.py ../../.. ce1a6599dda77fb95e06a0f03311298d54882931 /tmp/triple-history.json
```

Files of up to 16 MiB with no NUL in the first 8 KiB are eligible. Single numbers have ASCII-alphanumeric boundaries. The tuple query considers all six permutations, common punctuation including line breaks, and a separate nearby-three-squares probe. The counts therefore differ from the UTF-8 snapshot scan, which has decimal-digit boundaries and a 32 MiB cutoff. Neither lexical test finds every mathematical encoding. For example, the square-sum record's 97,113,127 reconstructs this triangle without spelling out its sides. A file containing three separate numerals somewhere can be hundreds of pages long.

The wider snapshot audience includes three Git identities for successive stages of the same mathematical lineage. Historical content repeated in multiple snapshots does not supply new corroboration. The search does not claim access to every private organization, discarded branch, uncommitted draft, binary attachment or worldwide repository. A separate reachable-history test of the earlier dedicated tournament repository examined 550 distinct text versions and found zero adjacent triple patterns. Its archived single-number mathematics is covered by the owner-only inventory.

## Exact historical counts

| Observable | Paths at the pinned tip | Distinct file contents across its history |
|---|---:|---:|
| Eligible text | 173,467 | 167,401 |
| Literal 15 | 54,321 | 73,132 |
| Literal 112 | 6,447 | 24,144 |
| Literal 113 | 5,669 | 25,768 |
| All three somewhere in the same text | 1,995 | 19,304 |
| Adjacent triple or square-expression query | 17 | 19 |

One blob can be mounted at multiple paths, so the first count can exceed the historical distinct-content count. The size limit excluded 33 distinct blobs and the NUL probe excluded 980. Seven historical blobs missing locally were retrieved from the pinned repository's Git object API, verified against their SHA-1 object IDs, and searched under the same filter. All seven were historical-only text, two contained 15, and none contained 112 or 113. Traversing the combined object databases confirmed zero missing reachable objects. The [machine-readable receipt](history-receipt.json) records paths, line numbers, historic-only IDs and the seven recovered IDs.

**Fourteen of the 17 current paths carry the triple mathematically in seven contexts.** The September semicircle table, the October Farey tournament masses, the twin-prime tree, the residue-290 factor guard, and the centered Moore calculation account for the five contexts found by the one-line search. The multiline Farey JSON adds a further path for an already identified result. Two multiline arrays give additional contexts:

- The [October elliptic contact output](../square_sum_contact_step_bound_20261019.json) records the triple for the anchor slope 8/7, the first allowed translate index 10, and a neighboring hypotenuse with 447 digits. The [proof](../square_sum_contact_step_bound_20261019.md) explains why the search budget is unbounded over anchors.
- The [November square-path census](../session257_permutohedron_squares_20261111/gram/results.json) gives 12,543 sites, the edge-color counts (112,6271,6159), and a decoded tournament with 129 Hamiltonian paths. The [reconstruction proof](../session257_permutohedron_squares_20261111/gram/PROOF.md) recovers the primitive triple from those three counts.

The other three hits are neighboring rows of a runner-signature table, entries of a permutation, and entries of a balanced-circuit image array. The two extra historical-only versions are earlier copies of the September semicircle note and its output. They add no new context. This classifies each formatted full-triple hit in the pinned primary ancestry while leaving the separately computed single-number contexts available in the research report.

## Changes after the frozen baseline

While this search was running, commits `a5ee347358` and `660030a397` added an independent synthesis and a split-circle Petersen over the same prime. The [concurrent report](../moore113_farey_elliptic_archive_20261201/README.md) recovers the guard masses as squared spectral proportions in a Moore transposition, conditional at degree 57. Its [split-circle construction](../moore113_farey_elliptic_archive_20261201/SPLIT-CIRCLE.md) works unconditionally. [Our explicit cover](SPLIT-LIFT.md) explains precisely how the prime cycles in the 113-vertex Gaussian graph lift there. These later notes are cited as subsequent work and excluded from the historical occurrence counts.
