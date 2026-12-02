# A pentagon determines every four-coordinate contact count

**PROVED for every diameter-two Moore graph of degree $d\ge3$.** Fix a pentagon $C$, with its five positions labeled in cyclic order. For each disjoint pentagon $D$, record which vertices of $C$ have a neighbor in $D$, and which of the corresponding neighbors are adjacent on $D$. The entire distribution of these labeled patterns depends only on $d$ and $f$, the number of induced Petersen graphs containing $C$. Every marginal asking for contacts at up to four specified positions of $C$ depends on $d$ alone. The joint counts below hold at each fixed $C$, with no transitivity assumption.

The [pentagon residual spectrum](../moore_pentagon_residual_spectrum_20261128/README.md) gave the first two moments and left two local parameters in the partner counts. The [pentagon leave](../moore_pentagon_leave_20_640_20261130/README.md) characterized Petersen completions by fixed points of a permutation. Counting the three- and four-position marginals links these results and removes the second parameter. The argument uses only adjacency and unique common neighbors.

## Degree 57, conditional on existence

Write $j$ for the number of edges between $C$ and $D$. Such edges form a matching. When $j=2,3$, let $s,t$ count the edges induced by the matched vertices within $C,D$, respectively. Each table entry counts actual disjoint partners of the fixed pentagon. The two ordered types on a common row have the indicated count **each**.

| Cross edges $j$ | Ordered shape $(s,t)$ | Number at $C$ | Necessary range |
|---:|---|---:|---:|
| 0 | One type | $36,383,149-f$ | 36,383,094–36,383,149 |
| 1 | One type | $18,933,475+5f$ | 18,933,475–18,933,750 |
| 2 | $(1,0)$ or $(0,1)$ | $757,625-5f$ each | 757,350–757,625 each |
| 2 | $(0,0)$ | $772,200$ | 772,200 |
| 3 | $(2,1)$ or $(1,2)$ | $14,575+5f$ each | 14,575–14,850 each |
| 3 | $(1,1)$ | $29,700$ | 29,700 |
| 4 | Complementary four-vertex paths | $275-5f$ | 0–275 |
| 5 | Petersen graph | $f$ | 0–55 |

Here $f$ is a fixed-point count of a permutation of 55 symbols, so $f\ne54$. The bounds impose necessary conditions. Realizability of a particular $f$ in degree 57 remains open.

If $a_j$ sums the rows for $j$, then $\sum_{j=0}^5 a_jz^j=A(z)+f(z-1)^5$, where $A$ is the polynomial from the table at $f=0$. In particular, the numbers of disjoint partners with an **even** and an **odd** number of cross edges are $38,670,874-16f$ and $18,992,325+16f$. These are parities of cross-edge counts. The parity of an invariant of the induced graph requires its own calculation.

## Port marginals and their proof

Set $q=d-2$ and let $S_i=N(C_i)\setminus C$. Each has $q$ sites, called ports. Each site outside $C$ has at most one neighbor on $C$, since two points of $C$ have distance at most two along it and a second such route would close a triangle or quadrangle. Thus the contacts between disjoint pentagons form a matching. There is a perfect matching between $S_i$ and $S_j$ exactly when $ij$ is a diagonal of $C$. Indeed a port in $S_i$ has a unique two-step route to $C_j$ for diagonal $ij$, and its intermediate site must belong to $S_j$. Edges for consecutive groups would close a quadrangle. The five port matchings therefore follow the pentagram.

For $U\subseteq V(C)$ let $M(U)$ count disjoint pentagons contacting every vertex of $U$, allowing other contacts as well. Write $r=d(d-1)^2/2$ for the number of pentagons through a vertex, $n_5=(d^2+1)r/5$ for the total, and $b=n_5-5r+4+5d(d-2)$ for the number disjoint from $C$. These follow by unique three-edge-path completion and the [pentagon intersection counts](../moore_chanpak_pentagon_packing_20261128/README.md).

| Specified $U$ | $M(U)$ |
|---|---:|
| Empty | $b$ |
| One vertex | $q(r-d^2+4)$ |
| Two consecutive vertices on $C$ | $q^3$ |
| Two diagonally opposite vertices on $C$ | $2q^3-2q^2+q$ |
| Three vertices inducing one pentagram edge | $q^2$ |
| Three vertices inducing two pentagram edges | $3q^2-2q$ |
| Any four vertices | $q$ |
| All five | $f$ |

**One position.** Fix a port $x$ attached to $C_i$. Inclusion-exclusion over pentagons through $x$ meeting $C$ has singleton contribution $(d-1)^2+4(d-1)$. The pair contribution is $2(d-1)+5$. The two adjacent pairs containing $i$ complete a length-two path in $d-1$ ways each. Five other pairs give an edge and an isolated site with one completion each. The triple contribution is two, given by the three-edge paths extending $x,C_i$ in either direction. No fourth position can occur. Thus $d^2-4$ pentagons through $x$ meet $C$.

**Two positions.** Take ports $x\in S_i,y\in S_j$ with $i\ne j$. If the ports are nonadjacent, they have one common neighbor. A pentagon through them closes by a remaining three-edge route $x,a,b,y$. A base site can occur only as $a=C_i$ or $b=C_j$. These specify one excluded completion when $i,j$ are consecutive (the two choices give the same route), and two otherwise. Of the $d-1$ pentagons through the ports this leaves $q$ or $q-1$.

If the ports are adjacent, $i,j$ are diagonal. Among the $(d-1)^2$ pentagons through their edge, exactly $2(d-1)-1$ contain $C_i$ or $C_j$, by counting the two length-two paths and their unique common completion. Any other $C_k$ on such a pentagon would sit opposite the edge $xy$. Since $k$ is adjacent to $i$ or $j$ on $C$, uniqueness of its two-step route to $x$ or $y$ forces $C_i$ or $C_j$ onto that pentagon as well. Thus $q^2$ disjoint completions remain. Counting the $q$ matched port pairs for a diagonal gives the table.

**Three positions.** If their pentagram labels induce one edge, there are $q^2$ choices of ports inducing an edge plus an isolated vertex. Each completes uniquely, using the two common neighbors of the isolated port with the edge endpoints. Neither common neighbor can be a base site, since the three ports attach to different groups. Independent triples cannot lie on a pentagon.

If the labels induce two pentagram edges, $q$ port triples form a path and $2q^2-2q$ form one edge plus an isolated port. For a port path the two endpoints attach at consecutive positions on $C$. Of its $d-1$ completions exactly one uses either endpoint's base neighbor, since these base neighbors are adjacent and close the same pentagon. Thus each path contributes $q$ disjoint completions. This proves $3q^2-2q$.

**Four and five positions.** Four ports on a pentagon must form a path. On four specified classes the pentagram is itself a path, so there are precisely $q$ such port paths. Each has a unique fifth site closing its two endpoints. That site is outside $C$ since the endpoints belong to distinct classes. The fifth is in the last port class exactly when the circuit of all five matchings returns its first symbol. Each fixed symbol of this permutation gives two joined pentagons with complementary cycle edges and five spokes, an induced Petersen graph. Conversely every Petersen graph containing $C$ contributes one fixed symbol. In particular, the number of partners with *exactly* four contacts missing a specified base site is $q-f$.

Möbius inversion on the 32 subsets now gives the exact labeled count $\sum_{V\supseteq U}(-1)^{|V|-|U|}M(V)$ for partners with contact set equal to $U$. The coefficient of $f$ is $(-1)^{5-|U|}$ for every individual subset. This combinatorial proof also recovers the remote pentagon count $36,383,149-f$, previously obtained from the residual spectrum.

## The shape on both pentagons

For two marked contacts, the totals with shape $(1,0),(0,1),(0,0)$, allowing further contacts, are respectively $5q^3,5q^3,5q(q-1)^2$ by the two-position proof. For three marked contacts the totals with shape $(2,1),(1,2),(1,1)$ are $5q^2,5q^2,10q(q-1)$. The last class splits by which of the two possible pentagram edges actually appears. Each choice contributes $q(q-1)$ at each compatible triple of base positions. A given marked pair cannot be adjacent at both ends, since that would create a quadrangle. Up to the dihedral symmetries of the pentagons these exhaust the ordered patterns. For three contacts the adjacency relations are disjoint subsets of the three pairs, and a subset of one or two pairs on a pentagon has the reflection exchanging its two symmetric sites.

A four-contact partner contributes $(2,2,0)$ to the three marked-triple types and a five-contact partner contributes $(5,5,0)$. Subtracting gives exact three-contact counts $h,h,10q(q-1)$, with $h=5q^2-10q+5f$. Contributions to the pair moments can now be subtracted as well. A triple type contributes $(s,t,3-s-t)$ to them. A four- or five-contact partner contributes respectively $(3,3,0)$ or $(5,5,0)$. This gives equal counts for $(1,0)$ and $(0,1)$ at each individual base, and gives $5q(q-1)(q-3)$ for $(0,0)$. The numerical degree-57 rows follow by taking $q=55$.

For a global count of **induced vertex sets**, let each base $C$ contribute its rows, combining the two reciprocal ordered types when needed. Divide the total by **2** at $j\le3$, **4** at $j=4$, and **12** at $j=5$. With at most three cross edges, no second partition into two pentagons is possible, since each mixed cycle would need two cross edges. At four contacts the induced graph is a Petersen graph with one spoke deleted. The Petersen graph has six partitions into complementary pentagons and a given edge lies on four pentagons, each in a different partition. Exactly two partitions survive the deletion. All six survive at five contacts. The global sum of $f$ over base pentagons is twelve times the number of induced Petersen vertex sets.

**FINITE-EXACT controls.** All 12 choices of $C$ in Petersen and all 1,260 in Hoffman–Singleton satisfy the full labeled pattern formula, including adjacency on the matched subset of $D$. The known graphs attain $f=q$. Thus their four-contact count vanishes, which cannot establish that $f=55$ in degree 57. From the repository root run the independent standard-library replay, which constructs both graphs and enumerates their pentagons directly.

```sh
python3 -B 05-knowledge/results/moore_even_odd_pentagon_20261202/contacts_check.py
```
