# Rule 90 on the metagraph tiling forces a sharp one-apex obstruction

**PROVED.** The linear Gilbreath parity triangle has an exact interpretation on a tournament with a marked Hamilton path. Every path cut is an optimal decoder. Yet among strong one-apex presentations on $N\ge6$ vertices, allowing **every** Hamilton path, the Rule 90 tilings occur for just two words, both of height $2^{N-2}+1$. Their universal content $G$ is exactly 1 for even $N$ and 3 for odd $N$. Thus the [63.813% density](chan-pak-universal-content-density.md) cannot be transported by requiring this tiling on the block itself. The same exclusion holds if either end of a metagraph line is allowed, for $N\ge6$ using two small finite cases.

## The cut decoder and its converse

Use the [marked tiling dictionary, THM-1430](../01-canon/theorems/THM-1430-the-tiling-class-metagraph-dictionary-and-which-tricks-pay.md). Mark a Hamilton path $0\to1\to\cdots\to N-1$ and let $b_{ij}$ be one for a backward chord $j\to i$, $j-i\ge2$. We use the [line convention of THM-4729](../01-canon/theorems/THM-4729-closed-and-open-tilings-hamiltonian-cycle-bipartition-of-the-metagraph-lines-and-the-forced-arrangement.md) that complements just these chords. There are $N-2$ seed bits $x_i=b_{i,i+2}$. For longer chords prescribe the triangular defects
$$
        d_{ij}=b_{ij}\oplus b_{i,j-1}\oplus b_{i+1,j}.
$$
The homogeneous case $d=0$ is Rule 90 on staggered coordinates. At fixed defects the seed determines the whole tiling. Complement switches $d$ to $1-d$.

At a cut after $k$, $0\le k\le N-2$, observe only the crossing chords
$$
 b_{i,k+1}\ (0\le i<k),\qquad b_{k,j}\ (k+2\le j\le N-1).
$$
Read the first list with $i$ decreasing and the second with $j$ increasing. Each solves for one new seed bit. Indeed the first involves $x_i,\ldots,x_{k-1}$ and the second $x_k,\ldots,x_{j-2}$, with coefficient one on both extreme bits and a known defect correction. This is a bijection onto $N-2$ independent bits. Thus every cut alone determines all other cuts. Under uniform seeds its entropy is exactly $(N-2)\log 2$.

A marked tournament is strong iff there is a backward chord across every cut. To see sufficiency, the vertices reachable from the last vertex form a suffix by the marked path. No backward arc can leave this suffix, forcing it to be the whole path. Thus every nonzero homogeneous tiling is strong. More generally, within any one defect class the chordwise XOR of any two distinct tilings is strong when the marked path is restored. No larger family has this pairwise property, since the first cut has only $N-2$ bits.

Conversely, suppose a single allowed list of four triples $(x,y,z)$ is to apply on every elementary triangle (two children $x,y$, parent $z$), and at order four every pairwise XOR is strong. Both $(x,z)$ and $(y,z)$ must be bijective readouts by the two end cuts. For each $z$, $y$ must therefore be a permutation of $x$. The two permutations must be different if each seed $(x,y)$ is to be allowed exactly once. With that seed requirement, $z=x\oplus y\oplus c$ for a fixed $c$. Hence the local rule is forced up to complement. The seed requirement matters. The triples with $x=y$ and $z$ free pass both cut tests and lose half the seeds.

## Which strong one-apex words survive?

Let deletion of a vertex $a$ leave a transitive chain. Write $w$ in chain order, with one for a vertex beaten by $a$. Strength means first bit one and last zero. Take any marked Hamilton path, with $L$ vertices before $a$ and $R$ after. Each side appears in increasing chain order. We may suppose $R\ge L$ by reversing the path and taking the converse, which reflects the tiling and preserves $d=0$.

All chords inside either side have bit zero. The apex-to-right chord bits at distances at least two are a constant $r$ by the recurrence, and likewise on the left. If $L=0$, strength gives $r=1$. Otherwise form the $L\times R$ rectangle $C$ of crossing bits from the left side to the right side, indexed in path order. An entry is one iff its left vertex comes **later** in chain order than its right vertex. Thus the bits are nondecreasing down columns and nonincreasing across rows.

For $N\ge6$, $R\ge3$. In the bottom row of $C$ each step right XORs the constant $r$. Three consecutive monotone entries force $r=0$. The bottom row is constant. If $L\ge2$, every entry above the bottom row and after the first column is zero. Indeed a one there would have both its left and lower neighbors one, contradicting Rule 90. In the penultimate row the third column now forces the bottom row to vanish, and the second column then forces that row's first entry to vanish as well. The first-column recurrence forces the left apex constant to vanish. All bits are zero, impossible.

Thus $L=0$ or $1$. For $L=1$ the bottom row must be all ones. In both cases the seed is $10\cdots0$, with every chord from the initial path vertex backward and all others forward. Undoing the reflection allows the reverse seed too. The possible apex words are exactly
$$
                10^{N-2},\qquad 1^{N-2}0.
$$
Indeed $L=0$ gives the former, and at $L=1$ the sole left vertex is last in chain order and the apex beats the whole right side. Conversely each word admits the required endpoint path. The order bound is sharp. At $N=5$ the seed $010$ allows $w=1010$.

For $d=1$ a side of length at least four is impossible since its consecutive four vertices have three zero chord bits. At $N\ge8$ some side has length at least four. At $N=6,7$ the finite certificate below tests respectively 16 and 32 complement seeds and finds no strong one-apex member. This proves the assertion for both ends of the line without assuming that either quotient by isomorphism preserves the marked seed.


## A precise collapse of the content distribution

Put $m=N-2$. The surviving tournament is a directed triangle with one of its three vertices replaced by an $m$-chain. Every nontrivial directed cycle uses both singleton vertices and a nonempty subset of the chain, necessarily in chain order. The [odd-cycle formula for the slot polynomial](../05-knowledge/results/chanpak_moving_root_and_module_interfaces_20261128/README.md#4-an-exact-module-substitution-interface-and-a-no-go-result-for-scalar-gadgets) therefore gives
$$
 P(t)=t^{m+2}+t\big((t+1)^m-(t-1)^m\big),\qquad H=P(1)=1+2^m.
$$
Indeed only odd subset sizes contribute, and no two such cycles are disjoint. This height cannot be $7p$ since powers of two modulo seven exclude $-1$. If prime, $m$ must be a power of two by factoring out any odd divisor of $m$ in the exponent. There is no claim on the number of Fermat primes.

For $f_j$ ordered covers by $j$ nonempty directed paths use the [content test](chan-pak-independent-questions.md) for $G=\gcd_j (j-1)!f_j$. Any prime $\ell\mid G$ divides $H$ and all integral $P(t)$, since $P(t)=\sum_j\binom tj f_j$. Suppose $\ell>3$. Evaluation at $1,2,3$ successively gives
$$
         2^m=-1,\qquad 3^m=3,\qquad 0=9+1+1=11\pmod\ell .
$$
But at 11 the first requires $m\equiv5\bmod10$ and the second $m\equiv1\bmod5$. Thus only 3 is possible. By the content test at 3 this prime occurs exactly when $3\mid H$, equivalently $m$ odd. If $9\mid H$ then $m\ge3$ and $P(2)=2(2^{m+1}+3^m-1)\equiv-6\bmod9$, so $9\nmid G$. This proves the claimed parity law.

With all interior bits free, the fraction of strong one-apex presentations admitting the homogeneous gluing is exactly $2/2^{N-3}$. With any $k$ interior bits free the fraction is at most $2^{1-k}$. The independent local density calculation applies to the ambient presentations. Requiring the same marked block to satisfy the gluing makes this an exponentially thin event. The argument places no such restriction on a larger host containing the block or on an unrelated arithmetic partner.

## Gilbreath's wall and the missing integer

Set $p_1=3,p_2=5,\ldots$ for the odd primes and seed $x_i=((p_{i+2}-p_{i+1})/2)\bmod2$, $0\le i<m$. Absolute difference reduces to XOR modulo two, so the homogeneous chords are exactly the parities in the half-gap triangle. The corner bit $b_{0,N-1}$ indicates closure of the marked Hamilton path. For $N\ge6$, the initial two ones already make this tournament strong and rule out every one-apex presentation. More generally any $r$ seed ones with indices mutually separated by at least three give $r$ disjoint directed triangles. Deleting to transitivity costs at least $r$ vertices, and the same odd-cycle formula gives $H\ge3^r$.

This transfer retains all seed **parities** from any cut. It discards the positive even excess that matters at the wall. The two half-gap words $(1,1,1,1)$ and $(1,1,1,3)$ induce the very same tiling at $N=6$. The second ends its third difference at 2 whereas the first ends at 0. In full units their gap tapes are $(2,2,2,2)$ and $(2,2,2,6)$. Starting a left wall at 1, each next wall value is the absolute difference from the first entry in the current full tape. The former stays 1 and the latter ends at 3. They are synthetic tapes. This is an obstruction to any parity-only implication, not a prime counterexample.

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/chan_pak_pascal_tiling_cuts.py`. The [checker](../04-computation/experiments/chan_pak_pascal_tiling_cuts.py) enumerates both constant-defect families through order 11, tests every deletion for transitivity and recovers all corresponding chain words. It also counts nonempty ordered path covers on the extreme tilings through order 9 and compares $G$ directly.


## Stability and the importance of the two endpoint paths

**PROVED.** Put $n=N-1$. Let $t(w)$ count transitions in the one-apex word and put
$$
       e(w)=\min_{0\le L\le n}
       \big(\#\{\text{ones among the first }L\}
         +\#\{\text{zeros after }L\}\big).
$$
Let $K$ be the minimum number of defects $d_{ij}=1$ over **all** marked Hamilton paths. Putting the apex first or last gives the better endpoint cost
$$
 E=t(w)-\max([w_1\ne w_2],[w_{n-1}\ne w_n])
$$
using one-based indices. Indeed only the row or column of apex chords can contribute. We have
$$
          \min(E,t(w)+e(w)-22)\le K\le E.
$$
In particular if $e(w)>22$ only endpoint paths can minimize. A count based solely on interior insertion would miss these two exceptional viewpoints.

For an interior insertion read the two increasing lists in succession after deleting the apex. Write $w'$ for the tags in that order and $L$ for the first list's length. The apex chord bits are the left tags and the right complemented tags, omitting the immediate neighbors. Their transitions cost at least $t(w')-3$ on the apex column and row. In the first column of the cross rectangle $C$ each defect above the bottom row is the corresponding apex bit XOR the change in consecutive column entries. Monotonicity saves at most one bit. The same argument applies to the bottom row after its first column. This adds at least the split cost of $w'$ at $L$ minus four, allowing two omitted tags.

Every one of $C$ above the bottom row and after the first column forces a defect since its left and lower neighbors are ones. If $r$ of the first $L$ chain sites lie in the right list, the same number of later sites lie in the left list. Each of these $r^2$ pairs is inverted. Removing the bottom row and first column still leaves at least $\max(r-1,0)^2$ such ones, forcing distinct additional defects. Deleting the $2r$ misplaced sites leaves identical sequences in $w,w'$. Hence $|t(w)-t(w')|\le4r$, and the costs at the named split differ by at most $2r$. The resulting bound is $t(w)+e(w)-7-6r+\max(r-1,0)^2$, minimized at $r=4$.

With endpoints fixed and fair independent interior bits, $K/n$ tends in probability to **one half** with exponentially small tails at fixed deviations. In fact $t(w)-22\le K\le t(w)$ and the first $n-2$ transition bits are independent by triangular inversion. The probability of $e(w)\le22$ also decays exponentially by a union bound over splits. Both statements survive conditioning on $G=1$ by its positive limiting density.

**Exact optimization.** Any interior minimizer has $\max(r-1,0)^2\le7+6r$, hence $r\le8$. The interior of $C$ has at most $7+6r\le55$ ones. They form a Ferrers diagram in its lower left corner. For each split enumerate the fixed finite list of diagrams with at most 55 cells and choose a transition location on each of the two removed boundary lines. This gives $O(n^3)$ candidates overall, with the endpoint paths handled separately. Reject nonmonotone rectangles. Each remaining rectangle determines both increasing lists uniquely, since the zero-based chain rank of left entry $i$ is $i$ plus its row sum. Test the two arcs adjacent to the apex and count defects. Even direct $O(n^2)$ evaluation per candidate gives an exact $O(n^5)$ optimization.

The same checker enumerates all strong one-apex words and all their Hamilton path splits through ten vertices for the endpoint identities and the interior lower bound.
