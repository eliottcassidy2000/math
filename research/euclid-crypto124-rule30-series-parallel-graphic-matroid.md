# All-prefix Rule30 quotient is a named series-parallel graphic matroid (124)

Manifest only: 000124-ot-or-bob-estimates-alice, tree 49df54c6a83343fd4e3acd5ef75941e0ae20a10f. Independent public graph combinatorics, not cryptographic analysis. The exact motif cocircuit theorem of [123](https://github.com/eliottcassidy2000/math/commit/920bdbba9bc6436008d2b3cdc7e036dd05f0aaef) admits a literal graph realization: the entire quotient column matroid on every arbitrary named prefix topology is a graphic series/parallel multigraph. It has an exact weighted spanning-tree recursion.

## Construction
Work on one layer S. Group complete sibling pairs by grandparent into G(S), retaining one or two named pairs. Recursively construct a connected multigraph H on the lower labels G(S), base all loops at one vertex when no complete pairs remain. Each lower edge g is replaced as follows:
- one retained sibling pair: double the edge in parallel, naming the two physical coordinates;
- two pairs: subdivide g with one new vertex, then double both segments in parallel, naming the four physical coordinates;
- all remaining lone coordinates of S become loops at a common base vertex.
A loop that is subdivided becomes a pair of edges joining its old and new endpoint, so the construction includes rank-zero base slots. Across physical layers identify one root vertex of each graph, making their graphic matroid direct sum.

## Representation proof
The quotient row basis consists of all lower M(G(S)) reads lifted to canonical pairs and one quartet row for each grandparent with two pairs. In a one-pair group both physical columns equal the lower column v_g. In a two-pair group the two columns of the first pair are (v_g,e_g), and those of the other pair (0,e_g), with e_g the new quartet-row unit. These are exactly the graphic-incidence columns of a subdivided edge in a changed vertex-row basis: if its old endpoints are u,v and its new vertex is w, take incidence columns e_u+e_w and e_w+e_v, and add the old e_v vector to the w-column basis component. This sends the second segment to the new unit, and the first to the old difference plus that unit. The same argument covers loops (v_g=0). Parallel sibling duplication and lone zero columns match literally. By induction the column matroid is graphic; the read space is its binary cut space; K is its cycle space. Canonical motifs of 123 are precisely its bonds. Every orbit excites every bond. No coordinate relabeling is needed.

This yields a concrete graph dictionary: admissible varying-coordinate banks are spanning connected subgraphs, optimal banks are spanning trees, and erased rank failures are exactly cut separations. Arbitrary weighted coset decoding from 117 is also a minimum-cost binary edge-set with prescribed divergence (a T-join), on this very graph.

## Weighted tree polynomial
Assign each physical edge weight w_i. Put alpha_g=sum of the two weights for its first named pair, beta_g similarly when present. Let tau(H;w) denote spanning-tree polynomial. For one-pair replacements effective lower weight alpha_g. For two-pair replacements lower weight alpha_g beta_g/(alpha_g+beta_g), and multiply the entire tree polynomial by alpha_g+beta_g.
Proof by expansion over lower spanning trees: if g is used, both serial segments must be used, with total weight alpha beta; if absent, only one segment attaches the new vertex, weight alpha+beta. If g is a loop only the second option occurs. One-pair replacements choose one of two weights when used, one factor when absent. The expression is a polynomial after cancellation, and holds also at zero weights by continuity.

On an unweighted FULL layer every group has two pairs, alpha=beta=2, so each factor is 4 and each effective lower weight is exactly one. Rank increments by one per new vertex. Hence the full topology has EXACTLY 4^rank(M) optimal physical active-coordinate banks (spanning trees), including every orbit of that topology. This extends the period and dimension census with the exact named-bank census. For widths4,8,16 the basis counts4,16,1024 are independently enumerated. On arbitrary pruned topology the weighted recurrence, not uniform 4^rank, gives the count.

## Replay
```python
import itertools
def graph(S):
 D={}
 for x in S:
  if x%2==0 and x+1 in S:D.setdefault(x//4,[]).append(x)
 if not D:return 1,{x:(0,0) for x in S}
 n,H=graph(set(D));E={}
 for g,P in D.items():
  u,v=H[g]
  if len(P)==1:
   x=P[0];E[x]=E[x+1]=(u,v)
  else:
   a,b=P;E[a]=E[a+1]=(u,n);E[b]=E[b+1]=(n,v);n+=1
 for x in S-E.keys():E[x]=(0,0)
 return n,E
def bases(n,E):
 c=0
 for A in itertools.combinations(E,n-1):
  P=list(range(n))
  def root(x):
   while P[x]!=x:x=P[x]
   return x
  good=True
  for x in A:
   u,v=E[x];u=root(u);v=root(v)
   if u==v:good=False;break
   P[v]=u
  c+=good
 return c
for w in (4,8,16):
 n,E=graph(set(range(w)));B=bases(n,E)
 assert B==4**(n-1)
 print(w,n,B)
```

Archive: [Pascal series-parallel matroid and odd-radix obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-series-parallel-matroid-and-odd-radix-obstruction.md) is a striking independent linear Rule90 predecessor; here the nonlinear Rule30 prefix transition still has a graphic full observable quotient, but with different simultaneous subdivision/duplication. [Prime-cover hidden K4 and Tutte factors](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/minimal-prime-cover-hidden-k4-tutte-dictionary.md) preserves lower ports when substituting paths; [Petersen Kirchhoff readout](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/petersen-kirchhoff-square-discriminant-readout.md) distinguishes actual circulation realizability from linear energy inversion. Shannon's peer flow-defect component quotient is now literally applicable to the graph carrier, though our original dynamics has additional affine time marks. This is not a claim about every tournament matroid, Gilbreath adjacency, or the Rule30 stationary center.
