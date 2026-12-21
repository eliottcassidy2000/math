# Independent pin-path endpoints give 1,739 depth-six Moore ties

**Conditional on a degree-57 Moore graph, the farther endpoint needs at most 1,739 positive-distance ties at dyadic depth six**, just nine more than the 1,730 lower bound. Keep an entire reserve shore. The path reparenting replaces one child per pin by one child per path.

## A 47-shore bank has exactly 1,122 pins

Apply [the seventh-moment repeat-count replay](https://github.com/eliottcassidy2000/math/blob/32bb54227ba14a21932de0348fb4683caba0079c/research/cauchy-moore-seventh-moment-1754-depth-six-ties.md) with $b=10$ untouched shores and $q(x)=100x^3+44x^2-1451x-219$. The mean trace upper bound for $(7-M)q(M)^2$, divided by its value at $-8$, is
\[
25465661219549659046400/27355587336075038040000<1.
\]
(The replay changes only $b$ and the four coefficients, in increasing order $[-219,-1451,44,100]$.) Thus some 10-shore complement has **no** hidden $-8$ modes. The exact [complementary pin dimension](https://github.com/eliottcassidy2000/math/blob/109b795d22f81a49fbc4a6cda9515a2bccf11cbc/research/nemenyi-moore-five-shore-pentagon-moment-1789-ties.md) on the other 47 shores is $55\cdot47-1463=1122$.

Choose a coordinate basis of 1,122 pins on the selected 2,632 leaves $T$. Cover the induced graph on these pins by a minimum family of vertex-disjoint paths, allowing singletons. Choose one endpoint of each path. These endpoints are an **independent set**: adjacent endpoints of distinct paths would concatenate and improve the cover. In particular there are at most 400 (the ambient Hoffman coclique bound). These facts do not require a particular choice of minimum cover or of endpoints.

## Hall on the independent endpoints

Reserve one untouched shore. Use the other nine shores $U$ for children. For any set $W$ of the chosen path endpoints, write $w=|W|$, $N=2632$, $x=1_W-(w/N)\mathbf1_T$, and $c=(47-\tfrac12)/N$. The $T$-to-$U$ matrix $B$ has row degree nine and column degree 47. Its centered output $B^\top x$ is the $U$ part of $(A+\tfrac12 I)x$. On the full centered space the norm of this operator is $15/2$.

Crucially, the output **on $W$ itself** is constant $\tfrac12-cw$: $W$ is independent and $T$ has induced degree 46. Subtract that entire squared norm before bounding the output on $U$. Adding its constant component back gives
\[
 \|B^\top 1_W\|^2\ \le\
 w\left[\tfrac{225}{4}+\frac{(423-225/4)w}{N}
                 -(\tfrac12-cw)^2\right].
\]
The bracket is at most
\[
 56+(413.25/93)^2<81
\]
by completing the square. The sum of the entries of $B^\top1_W$ is $9w$. Cauchy–Schwarz therefore gives $|N_U(W)|\ge w$, and Hall matches each chosen endpoint to a distinct child in $U$. The subtracted output on $W$ is what saves the matching at nine usable shores.

## Reparent paths without losing a cut

In every path attach the **opposite** endpoint to its original center (for a singleton use that same vertex). Remove the original center edge at every other pin, then add the path edges and reparent the matched child below the chosen endpoint. The resulting graph is a tree on the same retained vertices: each path attaches once to a center and has one child at its other end. Rank is unchanged by reparenting because the same pin basis was kept.

For a downward cut below a pin, the indicator consists of a path suffix plus its one untouched child. Testing any candidate zero-flow relation modulo deleted coordinates, the root forces total sum zero and the center of that child gives a contradiction, since its branch contains exactly one leaf of the cut and no deleted leaves. An unmoved untouched leaf is checked the same way. At a center, replace the original branch indicator by $-7e_a-e_o$ modulo the projector kernel and deleted coordinates, as in [the earlier reparenting proof](https://github.com/eliottcassidy2000/math/blob/b60a6e37fc9e1014f86e1c052f6be4d2984892ea/research/nemenyi-moore-39-shore-spectral-matching-1826-ties.md). The changes from reparenting are signed additions of pins and outside children, none in the reserve. The root equation again forces total sum zero and the reserve center detects the coefficient $-1$ at $o$. For the reserve center's own cut use any other untouched center instead, since it has no changes.

Thus a generic rational $-8$ flow is nonzero on all tree edges. Weight the common-displacement ties by its absolute tree flows. The denominator 64 is unchanged because all edges are actual Moore edges with mass 63. The tree has $3249-2632+1122=\mathbf{1739}$ edges. This does not address existence of the graph.
