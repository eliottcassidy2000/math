# Round 4: A sharp barrier between blue and the first black line

**Proved at every order n≥8:** a poset tiling frame with exactly n−1 locks
has first positive defect 1, but every positive one-swap neighbor of blue has
defect at least floor((n−4)/2). The smallest peak defect on any adjacent-swap
route to the first black layer is quadratic in n. A two-reading ideal-DAG
algorithm finds that layer without climbing the barrier. This is about
the extended, marked poset model, not a proof of Chan–Pak.

## A grid with one shared cell

Take k,l≥2, q=k+l+1, n=q+3. Fix the consecutive arrows on chains
a1<a2 and b1<...<bq, plus b_k<a2 and a1<b_(k+2). Leave z isolated among
the locked arrows. This gives q+2=n−1 locks; the underlying lock graph
is **not** a tree. The two rows of A–B incomparable cells share just
column k+1. In the core order without z, let x,y count B vertices before
a1,a2. Exactly the cells
~~~
0≤x≤k+1,   k≤y≤q,   x≤y
~~~
are feasible; each encodes one core shuffle. Here the natural triangle
layout packs the two rows together, retains the common column as a
contact, and records z separately as a cut coordinate. Flattening the
two rows without the shared column would lose the smallest black layer.

For any core shuffle the partner triangle defect is
~~~
D(x,y) = x(k+1−x) + (y−k)(q−y) + [(x=k+1) XOR (y≥k+1)].
~~~
Indeed a defect triangle comes from a comparable pair straddling a vertex
incomparable with both. The row of a1 and that of a2 contribute the products
of their split counts. The shared column is the only B vertex
incomparable to both A vertices, and contributes exactly when they
straddle it. Inserting z adds the number of comparable core pairs
straddling its insertion cut. In an interior cut this is ≥min(k,l)+1:
a cut splitting B crosses at least q−1 pairs in B alone; if all B is on
one side, the lone A vertex on the other side has at least min(k,l)
comparabilities to B and one to the other A, or both A are on the other
side and contribute k+l. At either end z adds nothing.

Put m=min(k,l). The four blue endpoints are (0,k) and (k+1,q), each with z
at either end. The only defect-1 endpoints are (0,q), with the same
two choices of end. The fourth row-pure corner (k+1,k) is infeasible; any
split row costs at least m. From the blue corners, moving x from 0 to 1 or y from q to q−1
in the respective corners yields defects k and l. The other core moves
switch the shared-column indicator and cost l+1 or k+1, respectively.
Moving z inward costs at least m+1. Thus the best blue neighbor has defect m.
The nearest first black endpoint lies m+1 swaps away, since one row
must traverse its full coordinate range, and moving that row attains
the distance.

### The barrier is exact

Let the peak of a route be its largest intermediate defect. The
minimum peak from any blue endpoint to either defect-1 endpoint is
~~~
B(k,l) = floor((m+1)^2/4)+1.
~~~
For the upper bound keep z fixed at its end and vary only the shorter
row. The shared column charges one after leaving the blue corner,
and a split product peaks at the displayed half-square.

For the lower bound choose one central level for each row that maximizes
its split product. A route must visit at least one central level:
one coordinate starts at the opposite end from its position at the
target and changes by at most one in a swap. At the **last** visit
to either central level, the other coordinate is already on its
target side or at its own center; otherwise it must later cross its
center. Hence x<k+1 and y≥k+1 at that time. The shared column costs one,
and a central product costs at least floor((m+1)^2/4). Motion of z
adds only nonnegative cost. This proves equality, not just a local
bottleneck. Choose k=floor((n−4)/2), l=ceil((n−4)/2) for a family at
every n≥8 with leading peak n²/16.

**Ordinary Hamilton counts.** By the positive
[Grinberg–Stanley cycle-pack formula](https://arxiv.org/abs/2307.05569),
a partner with b directed triangles has H≥1+2b, so every route also
reaches H≥1+2B(k,l). The first black partners themselves have H=3:
when the sole cyclic triangle is contracted, every exterior vertex
must beat all three or lose to all three (mixed adjacency would create
another), and the quotient is transitive. The product rule gives three.
For n=8 the exact minimum Hamilton-count peak is **9** by independent
subset/path recurrence and full sublevel reachability, compared with the
triangle-derived bound 7. This is a finite exact reading, not an
asymptotic formula for the Hamilton peak. The same board shows why
replacing the directed odd-cycle pack statistic by just triangles
can erase information about a route.

## The global calculation only needs two readings

Round 1's ideal DAG assigns additive vertex-position costs, up to a final
constant, to extension paths. To find the first black layer without
computing the whole defect polynomial, keep the **two least distinct**
prefix costs at each ideal, with one predecessor per reading. To update an
ideal, translate each predecessor's two readings by its edge cost, and
keep the least two distinct values of their union. Any third distinct
value from one predecessor is strictly dominated by two distinct values
from that same predecessor even after translation, so it cannot be
either retained reading at the next ideal. This proves correctness in
rank order, with signed increments allowed. At the final ideal, if the
minimum is zero the second reading is the first black defect, if one
exists; if the minimum is positive it is already the first black
defect. The same proof works for the least K distinct readings. The
two-reading algorithm takes O(number of ideal-DAG edges) arithmetic
operations once the reachable ideal graph and scores exist. This
does not claim polynomial time in general poset order or solve the
unmarked absolute-count inverse. On the projected two-row rectangle
the state count is O(kl), no matter how high the swap barrier.

## Choose the board by the question, not by a universal coloring

- **Original axis-blue:** retain the path-rooted presentation mark. It
  is a reflection test, not a test for two transitive endpoints.
- **To count new labelled blue:** apply the conjugate-order characterization
  in [Round 3](ROUND-3.md) to the incomparability graph. Gallai's canonical
  modular decomposition gives a polynomial-time exact count without
  running general 3-SAT: multiply d! for each complete quotient of arity d,
  two for each prime quotient and one for each edgeless quotient,
  rejecting any non-comparability prime quotient. The transitive
  orientations of the quotients lift independently. See
  [Münch, Rutter and Stumpf, §2.2](https://link.springer.com/article/10.1007/s00453-023-01188-y).
  Divide by two to count distinct labelled blue pairs when there is
  an incomparable edge. With none there is an identity endpoint.
- **To keep black exits distinct:** retain the frame or use the weighted
  unmarked multigraph. A deterministic transition on unmarked classes
  fails already at four vertices, even after the converse fold.
- **To lay out each order:** use modular midpoint/shell coordinates for
  pair recovery, choosing a unit stride (and a dummy at even order);
  use split stars or alternating paths to probe automorphism and
  converse, and use row/cut coordinates for exact defect descent. Here
  no score-compatible triangular shortcut can avoid the proven barrier
  along adjacent-extension moves. A nonlocal algorithm need not
  follow those moves at all.
- **To compare with Big O Speedrun:** the exact count baseline is
  stronger for these special blue instances than applying the general
  [3-SAT decision board](https://bigospeedrun.com/3sat). The two-reading
  DAG is a ranked shortest-path problem, not the general
  [weighted APSP board](https://bigospeedrun.com/apsp). Full exact
  defect histograms are coefficient computations, not the
  [Subset Sum decision board](https://bigospeedrun.com/subset-sum).
  Modular pair tabulation and the closure computation are different
  again from the arithmetic cost on the
  [matrix multiplication board](https://bigospeedrun.com/matrix-multiplication).
  No speedrun record or general complexity separation is inferred.

The concrete next inverse question is whether a strictly connected
tree with the same budget can force a comparable separation. The
present benchmark permits a disconnected lock frame. The separate
Hamilton-target question is whether additional ports retain enough of
the odd-cycle-pack data to turn a defect algorithm into actual control
of H, rather than only a lower bound. No new Chan–Pak value is claimed.

Replay: [round4.js](round4.js), [round4-receipt.txt](round4-receipt.txt).
