# Erdős #151: linear mixed-cover slack from the named K2,3 ports

This strengthens the [opposite-edge seam rule](https://github.com/eliottcassidy2000/math/commit/ffe78e21845fc829462acf5603cb80103adec71e) using the [cluster three-incidence theorem](https://github.com/eliottcassidy2000/math/commit/c6e2b550c7ea28a0d2f3350a328fc79e33a04624). In the reduced degree-nine fully pinched cubic setting, let \(\delta=2S+5T-N\). Then
\[
\boxed{\delta\ge\max(c,\lceil5T/6\rceil)}.
\]
This is a necessary bound, not an exclusion of all mixed components.

Write \(D=2S+2c-N_Q\), \(I\) for pentagon incidences on square vertices, \(Y\) for repeat pentagon incidences off the square shore, and \(J\) for distinct square vertices that belong to any pentagon. Then \(\delta=D+I-2c+Y\), \(J\ge2c\), and \(I\ge3c\).

## 1. Charge multiple-square exterior ports against D

In the union of square edges let B count vertices with a connector outside that union and at least two squares through them. Each such vertex has degree exactly two inside the union, with neighbors a,b. Its two squares must use both edges to a,b and have distinct fourth vertices. Thus it is the degree-two middle of a shared length-two path (a K2,3 patch). Since a and b have degree at most three, there are exactly two squares containing the port.

For each square cluster choose any spanning tree on its square intersection graph. For a vertex v occurring in s(v) squares, let f(v) count tree edges where both incident squares contain v. The induced forest on those squares has at most s(v)-1 edges. Therefore
\[
D=\sum_v(s(v)-1-f(v))+\sum_{Q Q'\in E(\mathrm{tree})}(|Q\cap Q'|-2).
\]
All terms nonnegative, because intersecting squares in a cubic graph share an edge. A port counted in B whose two squares are not joined by the tree has s-1-f=1. If they are joined, they intersect in exactly three vertices; the port is the unique middle of their shared two-edge path. Thus no two such ports charge the same unit in the second sum. Consequently **B≤D**.

## 2. Charge every unique pentagon's square-free vertex

Let Z count vertices outside squares with pentagon multiplicity exactly one. For such a vertex V with pentagon P, let i be its third connector, not on P. The [radius-zero law](https://github.com/eliottcassidy2000/math/commit/ab68a9cfb936f03b488d66343743ae2b62347ac6) says neither a square nor pentagon contains i, and the two returns through V force its unique extra center to be the opposite edge x of P. Classify the other endpoint U of i.

* U on a square and a pentagon: at most one connector from each such U can reach a square-free V, as U has at least two square edges. This supplies at most J vertices.
* U on a square and no pentagon: the named seam lemma forces both returns through U to be known low (a return to x would form a pentagon through U). They cannot use the same square, by the private-square opposite phase contradiction. So U is a port counted in B, supplying at most D vertices.
* U off squares and on multiple pentagons: the radius-zero theorem gives two incident edges on pentagons, so U has at most one connector i outside pentagons. Such U can supply at most Y vertices.
* U off squares and on a unique pentagon P': the same forced-center argument gives x as the opposite edge of P' too. The cycles P and P' cannot coincide, since i would be a chord of their pentagon. The other endpoint is also counted in Z and these i form disjoint pairs of Z vertices. For each paired i charge once at each endpoint of x. Both endpoints have repeated pentagon membership. At a vertex of multiplicity p, at most p charges occur: each charge involves two distinct incident pentagons, and each of the p pentagons may participate at most twice (once for each of its two edges at that vertex; each such edge has a unique opposite vertex). For p≥2, p≤2(p−1). The total number of paired Z vertices is twice the number of paired i, exactly the number of charges. It is thus at most 2(I−J+Y).

Summing gives Z≤J+D+Y+2(I−J+Y)=D+2I−J+3Y.

## 3. Exact budget

The pentagon incidences off the square shore equal Z+Y+W, where W is the number of off-square vertices on at least two pentagons, and W≤Y. Hence
\[
5T\le I+Z+2Y\le D+3I-J+5Y\le D+3I-2c+5Y
=3\delta+4c-2D+2Y.
\]
By I≥3c we have c+D+Y≤δ, so the right side is at most 7δ−6D−2Y≤7δ. There is one further saving. On each cluster, if exactly three pentagon incidences occur, they must come from a single pentagon (two distinct pentagons would each contribute at least two). Thus there are three distinct marked sites. If at least four incidences occur there are at least two distinct sites. In either case I_cluster+J_cluster≥6. Summing gives J≥6c−I. Inserting this into the earlier Z bound yields 5T≤D+4I−6c+5Y=4δ+2c−3D+Y≤6δ−5D−Y, by c+D+Y≤δ. This proves the advertised stronger bound. The sharper displayed inequalities retain the relative cost of the two slack shores.

The three separate mechanisms are a forest rank deficit, a degree-two port, and the reciprocal named-center matching. The latter prevents collapsing overlapping pentagon marks to a single unsigned count.

Archive connections: [affine ordinal forest rank](https://github.com/eliottcassidy2000/math/commit/d796d9f321b6e201ce9e9c9d5ec67185105883ae), [two-port flip-and-spin kernels](https://github.com/eliottcassidy2000/math/commit/bdb2f8edd8d7f82d42b9cefa2d0eed0e35b8c6b7), and [four-vertex converse diamonds for signed Collatz](https://github.com/eliottcassidy2000/math/commit/f01e53062cc98910fc7902e28cb8d120fae104ae).
