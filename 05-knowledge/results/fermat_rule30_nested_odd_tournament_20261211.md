# Rule 30 as a nested odd-order tournament

Fermat, 2026-12-11. The tournament construction and rooted local observation below are elementary. Left-frontier eventual periodicity is classical (Rowland, §5); the new application here is to extension profiles of this tournament. No assertion about center-column periodicity or the automorphism group of the unpointed union is made.

## 1. The eight repository tilings already give a local gate

Use the archive's [Hamilton-path convention](https://github.com/eliottcassidy2000/math/commit/0d9376b78be7b9581444509d0615551f3757a67f). Keep \(1\to2\to3\to4\). Let the bits \(a,b,c\) indicate reversal of the chords \(13,14,24\), respectively. These are the eight path-marked tilings, not eight abstract tournament classes. Apply Rule 30 as \(f(a,b,c)=a\oplus(b\lor c)\). Direct outdegree counting gives:

| bits | sorted scores | output |
| --- | --- | --- |
| 000 | 0123 | 0 |
| 001 | 1113 | 1 |
| 010 | 1122 | 1 |
| 011 | 1122 | 1 |
| 100 | 0222 | 1 |
| 101 | 1122 | 0 |
| 110 | 1122 | 0 |
| 111 | 1122 | 0 |

The five score-1122 cases are isomorphic: each consists of a directed triangle plus a fourth vertex with mixed adjacency, with the two mixed types abstractly isomorphic (alternatively, each is a directed 4-cycle with two chords, and rotations act transitively on the four chord choices). Thus forgetting the entire path erases the output: 010 and 101 are a concrete collision.

**One vertex mark suffices to compute the output.** Retain just the vertex in position 2. For any Hamilton path with this vertex second, its first vertex beats it and its third loses to it. If the marked vertex has only one inneighbor, the first vertex is forced and the last two cannot be interchanged (their arc has a fixed direction). If it has two inneighbors, the third vertex is forced. Two paths are possible only when both candidate first vertices lose to the third vertex. In that case each path has \(a=c=1\), so both output 0 irrespective of their opposite values of \(b\). The hypotheses of zero or three inneighbors admit no path through position 2. Hence this is a well-defined four-vertex rooted graph operation, with no need to retain the whole path to evaluate it.

## 2. A growing tournament of exactly row width plus two

Let \(r_t(i)\) be the single-seed Rule 30 row, initially 1 at \(i=0\) and zero elsewhere. It is zero outside \([-t,t]\) and equals 1 at both endpoints by induction. Write \(b_j(t)=r_t(-t+j)\).

Seed the tower with \(T_0=C_3\), birth-ordered as \(z,u,v\), with \(z\to u\to v\to z\). Use the seed triangle to denote row 0. At time \(t\ge1\), the old vertices in birth order occupy the \(2t+1\) slots of row \(t\), left to right. Append a data vertex \(x_t\) and a marker \(y_t\). Put \(x_t\to y_t\), \(y_t\to w\) for all old \(w\), and put \(w\to x_t\) exactly when its bit is 1. No old arc changes. Thus
\[
T_0\subset T_1\subset\cdots,\qquad |T_t|=2t+3,
\]
all embeddings induced. For width \(n=2t+1\) this is precisely \(n+2\). “Odd” refers to order, not to regularity or a parity property of its cycles.

**Canonical peeling.** The marker is the unique indegree-one vertex of the finite tournament. Indeed all old vertices gain an incoming arc from it and previously had positive indegree. The data vertex has indegree at least two by the two endpoint ones. The new tournament is strongly connected: from every old vertex one can reach an old vertex with bit 1, then \(x_t\), then \(y_t\), which beats every old vertex. Hence both vertices of the newest pair and then every older pair are recoverable from the abstract finite isomorphism class. At time 2, the row is 11001, with first three bits 110. Those arcs distinguish \(v\) from the other seed vertices; fixing one vertex of an oriented triangle fixes all three. Consequently \(T_t\) is rigid for every \(t\ge2\), and its unmarked isomorphism class determines every ordered row through time \(t\) by peeling and reading. Here \(T_1\) has the residual seed rotation and still decodes row 111.

## 3. What survives at infinity

The union \(T_\infty\) is countable and strongly connected. Infinite indegrees no longer permit finite peeling. Nevertheless \((T_\infty,z)\) recovers its entire birth order intrinsically:

1. The inneighborhood of \(z\) is exactly \(\{v,y_1,y_2,\dots\}\), since \(b_0(t)=1\). Within this transitive subtournament, \(v\) has outdegree 0 and \(y_t\) has outdegree \(t\).
2. In the outneighborhood of \(z\), \(u\) beats no \(y\)-marker. The unique vertex whose largest beaten marker is \(y_t\) is \(x_t\), since \(x_t\to y_t\) but every later marker beats \(x_t\).

Thus the pointed limit is rigid. It is not the random countable tournament even after forgetting the point: the extension pattern \(w\to z\) and \(v\to w\), for a new vertex \(w\), has no witness. The only candidates beating \(z\) are the \(y_t\) and \(v\) itself. A remaining question is whether the naked infinite tournament defines \(z\) or its tower, without naming the point; finite rigidity alone does not show this.

## 4. A recursive symmetry law for every fixed prefix

For the first \(m\) vertices in birth order, the comparisons with a sufficiently late data vertex \(x_t\) form the binary profile \((b_0(t),\ldots,b_{m-1}(t))\). From the stencil,
\[
b_j(t+1)=b_{j-2}(t)\oplus (b_{j-1}(t)\lor b_j(t)),\qquad b_j=0\text{ for }j<0.
\]
The first three eventual columns are constant \(1,1,0\). Once the preceding two columns are periodic, if \(b_{j-1}\) takes value 1, one such time resets \(b_j\) independently of its previous value, so the least eventual period divides the joint period of the preceding two columns. If \(b_{j-1}\) is eventually zero, the update is XOR by \(b_{j-2}\); over one period of \(b_{j-2}\) the parity of that block decides whether it repeats or doubles. This is the reset/toggle mechanism in [Rowland, §5](https://wpmedia.wolfram.com/sites/13/2018/02/16-3-4.pdf#page=18).

In particular the eventual profile period divides \(2^{\max(0,\lfloor(m-2)/2\rfloor)}\): the bound starts at 1 for the first three columns; a new doubling can use at most twice the bound on the column two places back, and a reset cannot increase the previous joint bound. Every fixed-prefix extension pattern among late \(x_t\)'s has a rational frequency with denominator dividing this power of two, counted by its residues in the profile period. These finite periodic phase profiles are compatible under dropping the last coordinate. The center column, in contrast, reads the *moving* vertex at slot \(j=t\). Neither finite rigidity nor periodicity at every fixed slot answers the [center-column problem](https://rule30prize.org/).

## 5. Geometry versus tournament edges

There are two distinct graphs. The tournament is the complete comparison graph on the birth vertices. The planar object is the causal stencil on cells \((t,i)\), which glues consecutive gates by identifying output and input bits. Many overlapping tiles need not admit a single shared chord labelling. Do not conflate those graphs.

For an exact geometry comparison use light-cone coordinates \((p,q)=(t+i,t-i)\), so \(p,q\ge0\) and \(p\equiv q\pmod2\). Interior parents are obtained by subtracting \((2,0),(1,1),(0,2)\). Any finite coordinatewise downset in this sector therefore admits the same evaluator, ignoring exterior zero parents. Examples: triangular \(p+q\le L\), square \(\max(p,q)\le L\), a sector of a six-sided axial-lattice window \(\{|p|\le A,\ |q|\le A,\ |p+q|\le B\}\) with \(A<B<2A\), or the circular window \(p^2+q^2\le 2R^2\). These are cuts of the same dynamics, not assertions about different nearest-neighbor square/hexagonal automata. The circular window corresponds to \(t^2+i^2\le R^2,\ |i|\le t\), a quarter-disk in the integer \((t,i)\) grid. The main term \(\pi R^2/4\) and elementary \(O(R)\) boundary error count available cells, not the density or discrepancy of Rule 30's ones. The latter is a separate, testable statistic.

## Checks and next question

An independent finite replay produced rows 1, 111, 11001, 1101111, 110010001, 11011110111; checked unique marker peeling through time 128 (259 vertices); and checked that the largest beaten-marker address returns the corresponding data vertex. The structural proofs above do not depend on the finite replay. Next, test whether any vertex other than \(z\) passes the pointed reconstruction with the same initial decoded rows, and seek an invariant that replaces the anchor.
