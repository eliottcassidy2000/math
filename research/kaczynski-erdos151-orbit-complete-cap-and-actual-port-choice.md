# Erdős #151: original bank closure, orbit-complete lower budget and actual choices

This extends the [106 intrinsic polar-bank reduction](https://github.com/eliottcassidy2000/math/commit/c60ca7c454514b4624403d3ec51eff6d6266b02f) and [Euler's 12/28/106 cap calculation](https://github.com/eliottcassidy2000/math/commit/57118aab25b87be04a77b3a455baa4a52a519a58).

Euler's graph scanner chooses one canonical labeling per unmarked graph and lists the marked set in sorted vertex order. This is valid when the target bank family is invariant under port permutations (and global complement). It need not be sufficient for the greatest *ordered* subfamily after pruning: for example the reported six surviving masks in the four-port orbit of mask 10 are a proper subset of its 24-element complete orbit. The omitted coordinate orders are real relabelings of the same chart.

For a uniform game on all physical port orders, any closed family can be saturated by all coordinate permutations and global complement: equivariance transports its outgoing choice. Thus the greatest closed family must be orbit-closed, and it is sufficient to delete entire orbits whenever a chart fails. Starting at the true polar families, using the same clauses, the simultaneous survivor counts are

    cap 1: 22 -> 14 -> 8 -> 0
    cap 2: 64 -> 50 -> 14 -> 8 -> 0
    cap 3: 106 -> 106.

Therefore *no nonempty uniform one- or two-word family survives* the orbit-complete local game. This strengthens the earlier obstruction. It does not imply that the physical game can realize a losing sequence. The 106 and original 86 are invariant, so their previous closure proofs are unaffected.

The latter family I contains exactly eight orbit types and all 86 original inputs, and already closes; see [original-bank closure](https://github.com/eliottcassidy2000/math/commit/74dcd88b5ba6170c1a993203f5a316a6462c1c2d). Keeping actual outgoing port indices (not merely the output mask) gives the following census among the 111,244 original-bank trapped charts. An eligible port is one whose exact output is in I or is empty. Counts:

    eligible ports     charts
              1           132
              2          2394
              3         22818
              4         48326
              5         33758
              6          3816

All 132 unique-option charts have three incoming ports and an incoming bank of size two or three. They break down by input size, outgoing arity and output size:
    3,2,1:36; 3,3,2:50; 2,3,1:8; 3,3,1:28; 2,3,2:10.
Thus every two- and four-port chart can avoid one arbitrarily forbidden physical direction *locally*. This is not a claim that all older contacts can be avoided.

## Replay instructions

Use the functions in Euler's linked scanner. With F the 106 polar records (compute by double-perpendicular and the pinned/size test), set cs=new Map(scan(graphs(4),F).clauses). For each cap initialize S to the appropriate records. For every failed clause in any member of S remove its entire orbit, where canonical orbit keys come from applying every bit-coordinate permutation and the global complement and taking the smallest integer mask. Iterate simultaneously and the counts above follow.

For actual port counts, use scan(graphs(4),sourceRows()). Inside the loop over f of fits, begin ports=[]; in the branch nb<=3 append w iff bad===0 or F[W[w].length].has(bad), where F is the source bank sets already built in scan. Count the length once per trapped chart/bank. This retains all eligible choices, not just the minimizing ones. The histogram was replayed directly.

Archive ideas: the [Petersen projection-center stabilizers](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/harmonic_binary_petersen_projection_center_symmetry_orbits_20261210.md) distinguish a named count from a whole orbit; [A000568 canonical augmentation](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/rank_geometry_metagraph_20261026/enumeration/enumerate.py) retains all minimum canonical orders; [eight-plane unramified descent](https://github.com/eliottcassidy2000/math/blob/main/research/hodge-eight-plane-unramified-quadratic-descent.md) uses uniqueness before descent, reminding us that canonical chart data cannot supply physical symmetry unless the required transport is established.
