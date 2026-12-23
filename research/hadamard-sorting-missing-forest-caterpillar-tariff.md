# Sorting with forest-shaped missing comparisons: Fibonacci and caterpillar tariff

## Scope

Read the mathematical opening and common-bits discussion of [note 145](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000145-arbitrary-gates-superlinear-bound/README.md). Its arbitrary-gate wire theorem is much more general. Here we solve a separate finite problem for a fixed comparison bank, without any cryptographic application or claim to strengthen the source circuit theorem.

Use a marked set V of n distinct objects. A total order is a transitive tournament. Reveal all comparisons except the edges of an undirected graph F, and allow a further common binary message to identify the true order. For one revealed transcript the admissible orders are the linear extensions of its induced partial order. Write L(F) for the maximum fiber size and M(F) for the total number of matchings of F, including the empty matching.

**Theorem.** If F is a forest, L(F) <= M(F), with equality exactly when every component is a caterpillar (isolated vertices included). In particular a missing path on n sites costs exactly ceil(log2 F_(n+1)) extra bits, while a missing star on n sites costs ceil(log2 n). Here F_1=F_2=1 denotes Fibonacci.

## Upper bound: named leaf recurrence

Let v be a leaf of F with neighbor u. Fix a realizable transcript. Delete v. Its comparisons specify a partition of the surviving sites other than u into those before v and those after v. An extension of the deleted transcript admits at most one insertion of v unless u lies exactly at the cut between these two named parts, in which case it admits two. Deletion of u from a doubly liftable extension is injective, since u must be inserted at this uniquely prescribed cut. Therefore

 L(F) <= L(F-v) + L(F-{u,v}).

An isolated site has a unique insertion and contributes no factor. Matching counts satisfy the identical leaf recurrence with equality, proving the bound by induction. Across components the bound also follows by multiplication; concatenating component charts attains the product of their individual maxima.

## Caterpillar attainment

Choose a spine of each component so every other vertex is a leaf attached to one spine vertex. Make a block for each spine vertex: all its leaves in a fixed order, then the spine vertex. Place the blocks in spine order, and reveal the comparisons of this total order outside F. Let l_i be the leaf count of block i.

For any matching of the spine, every unmatched spine vertex independently has l_i+1 possible positions among its own leaves. For a matched consecutive pair (i,i+1), keep the first center at the end of its own leaves and move the second center from the end of its block to immediately before the first center. The only inversions from this operation are the matched spine edge and edges from the second center to its own leaves. Thus no revealed entry changes. Distinct selected spine matchings and distinct free positions produce distinct orders. The count is the weighted matching polynomial with monomer weight l_i+1 and dimer weight 1; exactly M(F), since a full matching chooses either a spine edge or at most one pendant edge at an unmatched center. This includes empty spine edges, stars and ordinary paths. The latter give M(P_n)=F_(n+1).

## Strictness begins at the subdivided claw

A noncaterpillar tree has a vertex with at least three nonleaf neighbors. Each supplies another neighboring vertex, giving the seven-vertex induced subdivided claw S. The six missing edges can be named (0,1),(0,2),(0,3),(1,4),(2,5),(3,6). It has M(S)=20: if no center edge is selected, 2^3 choices; if one center edge is selected, 3*2^2 choices. Exhaustively group all 7!=5040 orders by the revealed (remaining 15) comparisons. The maximum is 16, not 20. The short replay below gives a complete finite proof. Any tree containing S can be reduced to S by repeatedly removing leaves outside it (and other components independently); strictness propagates up the recurrence because the first term already has strict deficit and the second never exceeds matching count. Therefore the equality characterization follows.

The extra-bit tariff is exact: any binary message distinguishing every order in the largest fiber needs at least ceil(log2 L(F)) bits for a fixed-length register; local enumeration of each fiber gives a matching upper bound. This is a worst-case simultaneous common register, not an adaptive comparison lower bound.

```python
from itertools import permutations, combinations
from collections import Counter
V=range(7)
F={(0,1),(0,2),(0,3),(1,4),(2,5),(3,6)}
E=[e for e in combinations(V,2) if e not in F]
counts=Counter()
for p in permutations(V):
    pos={v:i for i,v in enumerate(p)}
    counts[tuple(pos[a]<pos[b] for a,b in E)]+=1
assert sum(counts.values())==5040
assert max(counts.values())==16
```

Independent JS verification: all unlabeled trees on 2 through 7 vertices (1,1,2,3,6,11 respectively) replayed against every labeled order. All 23 caterpillars attained the matching count; the sole noncaterpillar had maximum 16 versus 20. The difference is a genuine degree-three branching obstruction rather than a shared numeral.

## Joins

- [Rooted score-one defect and regular deletion cuts](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/research/rooted-tournament-score-one-defect-and-regular-deletion-cuts.md): a fixed named cut, rather than an unmarked count, determines whether two lifts coexist.
- [Pinned triangle parity arc tariff](https://github.com/eliottcassidy2000/math/commit/f85c31887a6686afd1e77175c13abe4c29bf2747): forest components and deleted comparisons carry exact but different invariants; here it is matchings, there binary incidence rank.
- [Meet-closed antipode determinant and chain Smith](https://github.com/eliottcassidy2000/math/commit/72bad287c4cbdaeae63282c7d4c44aefa31c0c1e): chain gluing has a closed recurrence; the subdivided claw marks the point at which the chain model stops being exact.
- Shannon's fixed-weight golden coefficient law (0856cad8ceadb0e2431eb410bbad9dbbd921c565) independently produces Fibonacci growth, but solves preservation of order by a scalar rather than recovery of unknown comparisons. The shared recurrence is the structural echo, not an equivalence.
