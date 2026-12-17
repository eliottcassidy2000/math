# Diameter two gives a sharp short-loop recovery theorem

The [interval tournament](https://github.com/eliottcassidy2000/math/blob/9a2931ff54421774a7140c53a9a1c7d827db558e/research/heraclitus-tournament-long-holonomy-after-coherent-pentagons.md) can hide independent returns after every directed loop through length five has passed. Here is a contrasting theorem for the carousel and other diameter-two tournaments. Group-valued arc labels may be noncommuting; reverse traversal uses the inverse. Keep named frames at the joins.

**Theorem.** On an n-vertex tournament of directed diameter at most two, there is a bank of exactly R=(n−1)(n−2)/2 directed triangles and quadrilaterals whose marked returns reconstruct every transport after gauging the star at a fixed root r to identity. In that gauge their loop words form a free basis of the 1-skeleton's fundamental group.

## Constructive proof

Let O and I be the out- and in-neighbors of r. Set every star edge to identity by the unique rooted vertex gauge. Read the following banks successively; loop starting points different from r are brought to r along their named star paths.

| Unknown arc | Directed cycle to read | Why all other arcs are already known |
|---|---|---|
| u→v with u∈O, v∈I | r→u→v→r | Both are star arcs |
| u→v within O | r→u→v→w→r, with v→w and w∈I | v has a two-step return to r; the O→I arc was read |
| u→v within I | r→w→u→v→r, with w∈O and w→u | r has a two-step route to u; the O→I arc was read |
| u→v with u∈I, v∈O | v→w→u→v | A shortest reverse route v→w→u cannot use r; its two arcs consist of one already read O→I arc and one within-side arc |

Each simple directed loop uses exactly one new nonstar label once. Ordered multiplication and inversion therefore solve for the label, without commuting anything. In a free group one can replace that unknown generator by the measured word while keeping all other generators: multiplying on the left or right by an invertible word in earlier generators is an elementary change of free basis. Inductively all the read words form a free basis. Filling just these loops kills the entire fundamental group.

The total report count is optimal for arbitrary real additive labels, by dimension, and for arbitrary labels in any fixed nontrivial finite group H, even with adaptive choice of loops: there are |H|^R assignments in a fixed root frame and a report has only |H| answers. We claim no optimal number of quadrilaterals separately. Every regular tournament has diameter at most two, since for any backward pair the needed out-neighbors and in-neighbors are two sets of size (n−1)/2 in the n−2 other vertices, so they intersect. On the five-carousel put voltage 2 on step-one arcs and −1 on step-two arcs. Every directed triangle sums to zero, but the directed quadrilateral 0→1→2→3→0 reads 5. Thus four is necessary already in the regular class.

The [independent replay](https://github.com/eliottcassidy2000/math/blob/a8a080463b1bc82b519a05f6c2308463b1e1f35f/research/code/heraclitus-tournament-diameter-two-loop-basis.cjs) checked every labeled tournament through seven vertices. The diameter-at-most-two counts for n=3 through 7 were 2, 0, 64, 1,680, and 110,048. Every selected word was a simple directed cycle with exactly its designated new arc.

## Two complementary general diameter bounds

1. **Flatness-only bound.** In a strongly connected tournament of diameter D, all simple directed loops of length at most min(n,D+2) certify flatness. For each transitive triangle a→b→c with shortcut a→c, append the same shortest return c→a to each path. The resulting directed closed walks have length at most D+2. A repeated vertex lets one delete a shorter based loop (up to conjugacy); induction on length makes both walk products identity when all their simple cycles have identity transport. Cancelling their common return gives equality of the two paths. Together with the directed triangular relations this gives every signed triangle relation, which in the star gauge kills every nonstar edge. This explains the contrast to the interval example, whose diameter is n−1.
2. **Exact-size reconstruction bound.** In a strongly connected directed graph with M arcs, n vertices, and root out-/in-eccentricities A,B, one can always reconstruct from exactly M−n+1 simple directed loop products of length at most min(n,A+B+1). Set a shortest-path out-arborescence from the root to identity. Process the edges of a shortest-path in-arborescence in increasing distance of the source to the root, skipping any edge already in the out-tree. Its source is reached on the out-tree, then take the new edge and finish on the already known in-tree. Afterwards each remaining edge can use its source out-path and its target in-path. The new edge occurs only once in each constructed closed walk; delete the other simple cycles and keep the simple cycle containing it. All other edges are known, so each selected loop solves one new label. When the two eccentricities are both ≤D this gives a 2D+1 bound with an exact report count, distinct from the all-loops D+2 flatness test. The diameter-two theorem improves that count-preserving length bound from five to four for tournaments.

## What transfers to the two named programs

Mac Lane's pentagon makes regroupings of a fixed list of marked transports agree. The theorem determines *which* loop products suffice to see the transport, including noncommuting registers in a binary-matrix permutation model. Real Neményi pressure periods land in an additive group; a torsion class that those periods forget does not become visible merely because the loop bank is complete. There is no claimed planar embedding or absolute-shtuka reconstruction in this finite comparison.
