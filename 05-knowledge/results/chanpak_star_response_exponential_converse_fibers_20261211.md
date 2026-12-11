# Exponentially many nonisomorphic tournaments with one labeled star-response table

2026-12-11. The table of a tournament B sends a subset S of its labeled vertices to the number of Hamilton paths after adding x, with exactly S pointing to x. Building on [Euler's converse observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796952928294589) and the [weighted cut formula](slack_seminar_chanpak_vertex_star_weighted_cut_20261211.md), the fibers of this table can be exponentially large. At order 21k there are 2^k pairwise nonisomorphic examples giving literally the same table on the same labels. For odd k≥3, there are at least 2^k/k such examples with all the tournaments strong.

## Independent reversals inside homogeneous blocks

Start with an arbitrary tournament Q and replace each vertex by a tournament block. All arcs between a pair of blocks follow Q. Suppose a given block B is vertex-transitive. Replacing this block by its converse preserves the whole labeled star table, with every other block and every star incidence fixed.

To prove this, fix S and partition Hamilton paths of the augmented tournament by their word of maximal constant-block runs, with x treated as a singleton separate block. Keep the positions and block labels of the runs, not their lengths. For each word, valid arcs between original blocks depend only on Q. Within each original block, the local object is an ordered cover by nonempty directed paths, one for each of its runs, with disjoint vertices exhausting that block. The only membership constraints are on the two endpoints adjacent to x, if present. Choices in different blocks multiply.

- No marked endpoint in B: reverse all runs, bijecting the covers in B with the covers in its converse.
- One marked endpoint in B: the total number of covers is unchanged under converse. For the marked slot (start or end of its fixed run), transitivity makes every vertex occur equally often. Thus the number with this endpoint in its prescribed set is unchanged as well.
- Both endpoints in B: the two marked runs are distinct, separated by x. Let M_ab count covers of B for which the earlier marked run ends at a and the later marked run starts at b. Reversing all runs and exchanging those two runs transposes M when going from B to its converse. This exchange is allowed because lengths were not specified. Both the row sums and the column sums of M are constant by vertex-transitivity, and these two constants agree by summing the matrix. Consequently the sums of M over S×(B−S) and (B−S)×S agree: their difference is the net row-minus-column sum over S∩B. This is exactly the needed equality under transposition.

This works for each run word separately and does not require the outer tournament or the other blocks to be vertex-transitive. Reversals in multiple eligible blocks can therefore be made independently.

## An explicit 21-vertex certificate

Use the first tournament B in [Brendan McKay's catalogue of noncirculant vertex-transitive tournaments of order 21](https://users.cecs.anu.edu.au/~bdm/data/othervttourn21.d6). At vertex 0, compare B's out-neighborhood with the converse of B's in-neighborhood. Both have the same outdegree multiset, and both have two arcs from internal outdegree 4 to internal outdegree 3. In the first neighborhood those arcs are 7→10 and 9→10 and lie in 2 and 2 directed triangles. In the second they are 17→20 and 18→20 and lie in 1 and 3 directed triangles. Hence the rooted local structures differ. Transitivity lets any hypothetical isomorphism to the converse be moved to one fixing 0, so B is not self-converse.

For a finite certificate the following row masks reproduce McKay's first entry; the two displayed automorphisms have joint orbit of size 21. Lists use the catalogue's 0-based labels.

```python
rows = [2046,495056,939794,1160342,1327008,1657230,1968700,
        704068,1532616,1762346,1954144,247565,60259,855143,827611,
        1253749,1594069,357433,629417,1218843,424071]
p = [1,15,10,11,8,7,4,17,6,18,16,13,14,3,19,0,2,5,20,12,9]
q = [2,4,17,1,10,19,9,8,12,14,18,20,16,6,0,7,11,13,5,3,15]
V = range(21)
A = lambda i,j: (rows[i]>>j)&1
assert all(not A(i,i) and all(A(i,j)+A(j,i)==1 for j in V if i!=j) for i in V)
for g in (p,q):
    assert set(g)==set(V)
    assert all(A(i,j)==A(g[i],g[j]) for i in V for j in V)
orbit = {0}
for _ in V:
    orbit |= {g[i] for i in orbit for g in (p,q)}
assert orbit == set(V)

def witness(invert):
    E = (lambda i,j:A(j,i)) if invert else A
    X = [i for i in V if E(0,i)]
    d = {i:sum(E(i,j) for j in X) for i in X}
    return [(i,j,sum(E(j,k)*E(k,i) for k in X))
            for i in X for j in X if E(i,j) and d[i]==4 and d[j]==3]

assert witness(False) == [(7,10,2),(9,10,2)]
assert witness(True) == [(17,20,1),(18,20,3)]
```

As a separate check of the run argument, subset DP compared all 3,776 nontrivial star-and-reversal cases on two ordered directed-triangle blocks and on three cyclically ordered directed-triangle blocks.

## Counting the isomorphism classes

Put a copy of B or its converse into each of k blocks, choosing independently and preserving the labels. With transitive Q, these are exactly the strongly connected components because the blocks themselves are strong. Indeed a vertex-transitive tournament has a single strong component, since its ordered component list is invariant. Any isomorphism preserves each block's position in the order, so all 2^k choices are nonisomorphic.

For strong examples take the cyclic outer tournament on odd k≥3, with each i beating its next (k−1)/2 successors. The outer tournament contains its spanning successor cycle, and so all blowups are strong. The blocks can be recognized intrinsically: vertices in the same block differ in their direction toward at most 19 other vertices, whereas vertices in different blocks differ toward all 21 vertices of some third block. To see the latter, a pair in the regular outer tournament cannot have identical directions toward every other vertex, since their outdegrees would differ by one. Thus any isomorphism of the blowups induces an automorphism of Q. The unique source in each out-neighborhood of Q is its next successor, so the automorphisms are exactly the k rotations. Each type-bit word has at most k isomorphic rotations, giving at least 2^k/k nonisomorphic strong examples in the same labeled fiber. The result concerns full star-response tables, not realization of a particular Chan–Pak target count.
