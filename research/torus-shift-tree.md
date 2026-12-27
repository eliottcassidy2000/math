# The polynomial carry can fail for a linear number of consecutive levels

**PROVED.** Write $I_T(z)$ for the enumerator of vertex-disjoint
packings of directed odd cycles in a tournament, including the empty
packing. Its value at two counts directed Hamilton paths by the
[odd-cycle formula](tournament-lyndon-even-graph-primitives.md).
For $Z=1+\sum_{j\ge1}c_j z^j$ put
$$
 R(Z)=1+(\lfloor c_1/2\rfloor+c_2)z+c_3z^2+\cdots .
$$
Then $R(Z)(2)$ is the unique odd integer at distance $1/2$ from
$Z(2)/2$. This follows by collecting the powers of two, since the
parity of $c_1$ gives $Z(2)\bmod4$.

* For every $m\ge10$, the polynomial $Z=(1+z)^m$ is realized by an
  ordinal sum of $m$ directed triangles. **None** of $R^t(Z)$ is
  any tournament's packing polynomial for $1\le t\le\lfloor m/2\rfloor$.
* Let $Z_m$ count circular binary words with no adjacent ones,
  weighted by $z$ per one. For $m\ge3$, $Z_m$ itself is never a
  tournament packing polynomial. For $m\ge70$, neither is $R^t(Z_m)$
  for $1\le t\le\lfloor m/10\rfloor$.
* For even $m\ge70$ all the scalar values in the second assertion
  **and seven times every one** are attained. They are $2^{m-t}+1$
  and $7(2^{m-t}+1)$ by [the signed forest](torus-odd-forest.md).

This separates the physical status of the whole polynomial from
realizability after evaluation. It also separates a formal factorization
from a decomposition into genuine strong components.

## A root test forces a single component

The [Zeckendorf cyclic transfer](../05-knowledge/results/gilbreath_zeckendorf_wrap_single_integer_primitive_divisor_erdos_20261212.md)
gives $Z_m=\lambda_+^m+\lambda_-^m$ where $\lambda_\pm$ are the
roots of $X^2-X-z=0$. Thus $Z_m(2)=2^m+(-1)^m$. Its coefficients are
$c_j=m\binom{m-j}j/(m-j)$, by marking a zero on the circle and
counting separated ones. Its $\lfloor m/2\rfloor$ roots are
$-1/(4\cos^2((2j+1)\pi/(2m)))$ for $0\le j<\lfloor m/2\rfloor$,
by direct substitution. Hence both input families have all roots
strictly to the left of $-1/4$.

Every strong component with at least five vertices contributes
a factor having a real root in $[-1/4,0)$. Here are the details.
Such a component contains a strong five-set. Start with a directed
triangle and enlarge a strong subset of size three or four by a
vertex with wins and losses against it whenever possible. If no such
vertex exists, the sets beating and losing to the subset are both
nonempty and there is an arc from the losing to the winning set by
strong connectivity. Take its endpoints and a triangle in the subset.

The five-set has at least three cyclic triangles since its outdegrees
are in $[1,3]$, sum to ten, and at most seven triples are transitive
by summing $\binom{d_i}2$. It also has a directed five-cycle. A
longest cycle can be enlarged by inserting a mixed vertex, or two
vertices as above if none is mixed. These four cycles form a clique
in the graph whose vertices are odd cycles and whose edges record
intersection. Its independence polynomial is the packing polynomial.
For a graph containing a four-clique take the smallest positive
$x$ at which any induced subgraph's independence polynomial at
$-x$ vanishes. Such $x\le1/4$ exists by the clique. All induced
readings are nonnegative there. Adding a vertex subtracts $x$ times
the reading after removing its closed neighborhood, so the whole
graph has a zero there as well.

Singleton components contribute one. The only other small strong
components have orders three and four and give $1+z$ and $1+2z$
by direct triangle counts. Thus the uncarried $Z_m$ cannot occur.
Indeed it has no root on $[-1/4,0]$ and its linear coefficient
$m$ and degree $\lfloor m/2\rfloor$ would force $m$ even with
$Z_m=(1+2z)^{m/2}$. This contradicts the distinct roots for $m\ge4$.

Now consider a carry depth $t\ge1$ in the indicated ranges. Write
$d=\deg Z-t$ and $B=\lfloor [z]R^{t-1}(Z)/2\rfloor$. Then
$$
 R^t(Z)=1+Bz+\sum_{j=1}^d c_{t+j}z^j.
$$
The following identity comes from Taylor's integral remainder:
$$
 1-R^t(Z)(-x)=Bx+\frac1{t!}\int_0^x
               (1-u/x)^t Z^{(t+1)}(-u)\,du .
$$
For $0<x\le1/4$ the derivative inside is positive by the product
over roots. The right hand side has strictly positive derivative
there. Thus at most one root counted with multiplicity lies in
$[-1/4,0)$. For the triangle input the same monotonicity extends
to $x=1$, and $B\ge\lfloor c_t/2\rfloor\ge5$, excluding zeros at
$-1$ and $-1/2$.

For the cyclic input take $x=1/2,1$. Up to $t$ the ratios
$$
 \frac{c_j}{c_{j-1}}=\frac{(m-2j+2)(m-2j+1)}{j(m-j)}
 \ge 6.4
$$
make the magnitudes $c_jx^j$ grow at least threefold.
Thus the partial sum through $t$, divided by $(-x)^t$, is at
least $c_t/2$. Meanwhile $|Z_m(-x)|\le2$ by the two transfer
roots, and $c_t x^t\ge m/2$. Consequently
$$
 R^t(Z_m)(-x)\le 1-Bx+2/x^t-c_t/2<0 .
$$
This excludes both small component factors. Since packing
polynomials multiply over strong components, any putative realizing
tournament has exactly one nonsingleton component.

## The packing degree costs too many paths

That component must have at least $3d$ vertices. By
[Busch, Corollary 1](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf/#page=4)
and [THM-4744](../01-canon/theorems/THM-4744-interval-chains-attain-busch-and-are-the-extremal-strong-tournaments-through-order-twelve.md)
its path count is at least $3\cdot5^{d-1}$. But the rounding
error accumulated over any number of halvings is less than one.

For triangles the floor exceeds $3^m/2^t+1$. To check, divide
the floor by $3^m/2^t$. The ratio decreases with $t$ and at
$t=m/2$ equals $(3/5)(\sqrt{10}/3)^m$. Already at $m=10$
the floor exceeds the required upper bound by more than one,
and both the ratio and $3^m/2^{m/2}$ increase thereafter.
For the cyclic input the exact scalar is $2^{m-t}+(-1)^m$.
Again the worst ratio occurs at the largest allowed $t$.
For $70\le m\le79$ direct comparison gives
$3\cdot5^{\lfloor m/2\rfloor-\lfloor m/10\rfloor-1}>
2^{m-\lfloor m/10\rfloor}+1$.
Increasing $m$ by ten multiplies the floor by 625 and the main
term by 512. This proves both exclusions.

## The two synchronized norm readings

At odd address $H>1$ take the two color-exchange sizes
$u=(H+1)/2,v=(H-1)/2$. These are consecutive, coprime and of
opposite parity. With $\omega^2+\omega+1=0$ the
[half-grid](half-natural-pythagorean-wedge-dyadic-exchange-gluing.md)
gives two norms and the same primitive triple:
$$
 E=N(u+v\omega)=\frac{H^2+3}4,\qquad
 G=N(u+iv)=\frac{H^2+1}2=2E-1,\qquad
 (u^2-v^2,2uv,G)=(H,G-1,G).
$$
This extends the [Eisenstein calibration](../05-knowledge/results/eisenstein_odd_leg_chanpak_calibration_20261203/README.md).
At $H=5,9$ the pair $(E,G)$ is respectively $(7,13),(21,41)$.
Thus $G,G+2$ recover exactly the four children of the two holes.
The step $H\mapsto2H-1$ doubles $v$. The norm $E$ triples in
this move only at $H=5$, by $(H+1)(H-5)=0$. In contrast
$H\mapsto3H$ acts on the consecutive pair by
$(u,v)\mapsto(2u+v,u+2v)$ of determinant three.

The [full Pell analysis](../05-knowledge/results/moore57_energy_20261227/NORMS.md)
classifies the other norm-triplings, allowing paths beyond this
particular doubling. The actual ternary tree on all coprime opposite-parity pairs $u>v>0$
has root $(2,1)$ and children
$$
                 (2u-v,u),\qquad (2u+v,u),\qquad (u+2v,v).
$$
They lie in the disjoint ratio intervals $(1,2),(2,3),(3,\infty)$.
The inverse in each interval is integral, preserves coprimality and
parity difference and decreases the larger coordinate. Ratio two
is the root and ratio three is forbidden. The first branch
preserves the consecutive strip, the other two leave it, and
tripling $H$ takes exactly $H$ first-branch steps. Thus all three
operations on cardinalities have a joint geometric interpretation
without requiring the whole ternary tree to be a tournament model.

In the coordinate $q=H-1=2v$, doubling from 2 to 4 takes
$E$ from 3 to 7. In the coordinate $q=v$ doubling from 2 to 4
takes $E=q^2+q+1$ from 7 to 21. It is the latter convention
that coincides with the [odd Collatz step](torus-odd-forest.md#collatz-in-the-same-coordinates)
$\mathcal C(7)=21$. That step acts on heights, while the norm
calculation acts on their half coordinates. Neither of these two
heights can be used as a tournament witness.

## What the binary tape and signed orbit retain

The circular supports defining $Z_m$ are exactly the no-adjacent-ones
inputs of the [twisted strip transfer](../05-knowledge/results/gilbreath_cyclic_zeckendorf_trace_compressed_fiber_transfer_erdos_20261212.md).
On binary strips the Gilbreath difference acts modulo two by
$1+S$, with $S$ cyclic shift. At a dyadic length $m$,
$(1+S)^m=0$ and the impulse at depth $j<m$ has
$2^{\operatorname{popcount}(j)}$ sites by multiplying the factors
$1+S^{2^k}$ selected by the binary digits of $j$. A single impulse
already leaves the no-adjacency domain after one step. The input
enumerator therefore counts sources for this dynamics, and is
not a polynomial evolution law for the rows. At $m=2^j$ the
uncarried scalar is a Fermat number for $j\ge1$. The usual
primitive-divisor exception at exponent six is absent from
the [cyclic decoding](../05-knowledge/results/gilbreath_zeckendorf_wrap_single_integer_primitive_divisor_erdos_20261212.md)
because its exponents are odd or divisible by four.

The exception does appear on the [signed lift](../05-knowledge/results/moore57_projection_20261227/DOUBLING.md).
At the Mandelbrot parameter $c=0$ the map is $z\mapsto z^2$,
whose bounded-orbit set is the closed unit disk. On its boundary
take $z=\exp(-2\pi i/63)$. Its exact period is six and the
second iterate reads exponents $-1,-4,-16\bmod63$, since
$2^6-1=63$. The map $z\mapsto z^7$ sends these to the
mod-nine triple $-1,5,-7$ and commutes with squaring. The
prime divisors 3 and 7 have orders two and three for base two.
The missing factor of three in the order at 3 is supplied
by the lift from 3 to 9, where the order is six. This realizes
the exception on a connected Julia set. Nothing about local
connectivity of the Mandelbrot parameter space is needed.

**Replay.** Run `python3 -B 04-computation/experiments/torus_shift_tree.py`.
The [output](../04-computation/experiments/torus_shift_tree.txt)
records direct support enumeration through length 16 and the
arithmetic checks. The proof for all lengths uses the inequalities
above. No Gilbreath, Fermat-primality or Chan–Pak completeness
claim follows.
