# The second Pythagorean orientation is a second cubic geometry

There is a precise version of the proposed hinge: a second primitive Gaussian orientation of a hypotenuse produces a second **unmarked** cubic graph with a distinct diameter. At \(5\) the single arithmetic orientation nevertheless has two geometric rails, and their uniquely possible Moore completion is Petersen. This separates the move from degree 2 to degree 3 from the later branching of cubic realizations. It extends the [Farey-edge and Berggren leg fence](fermat_farey_edges_and_berggren_leg_fence_20261209.md), [Platonic rooted duality](platonic_dual_five_mixed_pollock_ogg_20261209.md), [Paley–Moore matching](paley27_moore_seven_pyramidal_pollock_20261209.md), and [65 rehearsal](squaresum_prime_ports_ferrers_65_20261209.md). [Replay](../../04-computation/fermat_orientation_cubic_diameter_replay_20261209.js).

## 1. A degree-two cycle with a second marked direction

Let \(H>1\) be odd and have a primitive representation \(H=a^2+b^2\), \(a>b>0\). This is the parameter pair of the primitive Pythagorean triple \((a^2-b^2,2ab,H)\). Write \(r=a b^{-1}\pmod H\), defined since \(\gcd(b,H)=1\). Then \(r^2=-1\bmod H\). Sign changes and exchanging the two parameters correspond exactly to replacing \(r\) by \(-r\). Conversely for a root \(r\) the integer lattice
\[
 \Lambda_r=\{(x,y):x+ry=0\bmod H\}
\]
is stable under quarter-turn \((x,y)\mapsto(-y,x)\), so it is a Gaussian ideal. Its index is \(H\); a Gaussian generator therefore has norm \(H\) and is primitive, because the lattice contains \((-r,1)\). The sign-quotiented roots give exactly the primitive unordered representations. By CRT there are \(2^{\omega(H)-1}\) of them: the first independent extra sign appears as soon as \(H\) has two distinct prime factors. This is the precise arithmetic meaning of a second orientation.

Given \(r\), build the generalized Petersen graph \(G(H,r)\) with vertices \(A_x,B_x\) indexed modulo \(H\):
\[
 A_x\sim A_{x\pm1},\qquad B_x\sim B_{x\pm r},\qquad A_x\sim B_x.
\]
The old degree-two cycle is the \(A\)-rail. The alternative direction is the \(B\)-rail, and the matching supplies the third edge at every vertex. Since \(r^2=-1\), the map \(A_x\mapsto B_{rx}, B_x\mapsto A_{rx}\) is a genuine quarter-turn symmetry. The two arithmetic orientations \(r,-r\) in the **same sign class** give exactly the same graph; a root from a different sign class will give a nonisomorphic graph by the metric below. This is stronger than only distinguishing two visibly marked drawings.

**Why \(5\) is forced at the Moore hinge.** The [diameter-two Moore bound](https://www.mathpuzzle.com/MAA/29-HoffmanSingleton/Venn%20Diagrams/ibmrd0405H.pdf) is \(d^2+1\) vertices at degree \(d\). The degree-two pentagon attains it at 5; with this two-rail degree-three construction, \(2H=10\) is the only possible Moore size. At \(H=5\), the second direction is necessarily \(\pm2\), and the result is the Petersen graph. More generally, in any cubic diameter-two girth-five graph with a named pentagon, the five exterior neighbors of the pentagon must be distinct or there is a triangle or square. They therefore exhaust the remaining five vertices. Each gets one spoke and two other edges, giving the second pentagon. None of those edges can lie over an adjacent pair of the first pentagon, since that would form a square. So the other rail is forced to be the complementary pentagram order. No case classification beyond the ten-vertex bound is needed.

Thus the first **geometric** second direction occurs already at the single orientation of 5: \(1\) and \(2\) give complementary edge classes. An **arithmetically distinct second orientation** means a different choice for the second rail. Conflating these two statements would wrongly assert that the prime 5 already has two primitive representations.

For comparison, in this family girth is 5 at \(H=5\), 7 at \(H=13,17\), and 8 otherwise. A short cycle changing rails uses exactly two spokes (four spokes require length at least 8). If its lengths on the rails are \(\ell,k\ge1\), then \(\ell\equiv\pm kr\bmod H\), so \(H\mid\ell^2+k^2\). For \(\ell+k\le5\), the only possible odd \(H\ge5\) are 5,13,17. At 13,17 the required rail lengths are \(2,3\) and \(4,1\). In all cases there is the 8-cycle that traverses \(+1,+r,-1,-r\) with spokes between the moves. For broader girth context see [the general Petersen analysis](https://bpb-us-e1.wpmucdn.com/wp.txstate.edu/dist/1/556/files/2015/03/Component-connectivity-generalized-Petersen-graphs.pdf).

## 2. The graph diameter reads the larger Pythagorean parameter

**Theorem.** For \(H=a^2+b^2\) as above, \(G(H,r)\) has diameter \(a+1\) except at the Petersen case \((a,b)=(2,1)\), where it has diameter 2. Hence the distinct primitive orientations of fixed \(H\) give distinct (unmarked) graph diameters.

To prove it, put
\[
 \ell(z)=\min_{x+ry=z\bmod H}(|x|+|y|).
\]
It is the Lee distance in the cyclic Cayley graph with steps \(\pm1,\pm r\) (the usual Gaussian-quotient network; see [Moretó's treatment](https://people.ac.upc.edu/mmoreto/papers/Moreto-PFC2005.pdf)). The two same-layer rails of the cubic graph are different from that Cayley graph: crossing a spoke costs an extra move. The exact formulas are
\[
 d(A_0,B_z)=1+\ell(z),\qquad
 d(A_0,A_z)=\min\bigl(|z|_H,\,2+\ell(z)\bigr),
\]
where \(|z|_H\) is balanced cyclic distance. For a lower bound count the signed steps and the required number of spokes. For the upper bound collect all horizontal moves in one visit to each required rail. Rotations and the quarter-turn give vertex transitivity.

The kernel \(\Lambda_r\) has perpendicular basis \((a,-b),(b,a)\), of common length \(\sqrt H\). Round in that basis. Each integer coset has a point in its centered fundamental square, where \(|x|+|y|\le a\). A maximum of any signed linear form \(\pm x\pm y\) is attained only at a corner, since \(a>b>0\). The corners are half-integral (opposite parity), so integer points have Lee norm at most \(a-1\). For the reverse inequality take any integer point obtained by rounding a corner in each coordinate. That corner has Lee distance at least \(a\) from all lattice points: the four adjacent lattice vertices have Lee distance \(a\), while every other lattice point is at Euclidean distance at least \(\sqrt{5H/2}>a\). A rounded integer point lies at Lee distance 1 from the corner, so its coset has \(\ell=a-1\). This proves the Cayley diameter \(a-1\).

It remains to get a farthest Cayley site with pure-rail distance \(>a\). The four rounded sites at a corner have residues \(\pm(1+r)/2,\ \pm(1-r)/2\bmod H\). If one has balanced distance \(>a\), it forces the cubic diameter \(a+1\). Otherwise take balanced \(U,V\) for the two positive formulas. They satisfy \(|U|,|V|\le a\) and \(U+V\equiv1\bmod H\); for \(a\ge3\) this means \(U+V=1\). The odd integer \(r_0=U-V\) represents \(r\) and has \(|r_0|\le2a-1\). Then \(0<r_0^2+1<4H\); it is an even multiple of odd \(H\), so \(r_0^2+1=2H\). This gives another parameter pair \(a'=(|r_0|+1)/2,\ b'=a'-1\) in the **same** root sign class (for a gap-one pair the root is \(\pm(2a'-1)\)). The root correspondence makes \(a'=a,b'=b\). Now \(H=2(a-1)^2+2(a-1)+1\), exactly the size of the Lee diamond of radius \(a-1\); the proven covering makes this diamond bijective with the cosets. Its outer shell therefore has \(4(a-1)>2a+1\) sites for \(a\ge3\), more than can have pure-rail distance at most \(a\). This gives the missing farthest site and completes the proof. At \(H=5\) check diameter 2 directly.

## 3. Which Fermat entries stay single, and where the second graph appears

For \(n\ge1\), set \(M=2^{2^{n-1}}\), so \(F_n=M^2+1\). The canonical orientation is \((M,1)\). Any second one has \(a<M\), and hence strictly smaller graph diameter. A Fermat entry cannot be a proper power: an even exponent is excluded by the two consecutive squares around \(M^2+1\); an odd exponent \(k>1\) makes \((y^k-1)/(y-1)\) an odd factor \(>1\) of \(F_n-1\). Therefore for \(n\ge1\):
\[
 F_n\text{ composite}
 \quad\Longleftrightarrow\quad
 \text{a second primitive orientation}
 \quad\Longleftrightarrow\quad
 \text{a shorter-diameter cubic graph at the same order}.
\]
This does not require the divisor to be known on the graph side. Conversely it is not enough to know that larger cubic graphs fail the diameter-two Moore bound; that failure holds for the canonical graph whether or not an alternative exists.

| index | odd cycle | canonical cubic diameter | alternatives |
|---:|---:|---:|---|
| 0 | \(3\) | not a Gaussian split case | no square root of \(-1\) mod 3 |
| 1 | \(5\) | 2 | Petersen, only one root sign class |
| 2 | \(17\) | 5 | none |
| 3 | \(257\) | 17 | none |
| 4 | \(65537\) | 257 | none |
| 5 | \(4294967297\) | 65,537 | \((62264,20449)\) gives diameter **62,265** |

The F5 row uses the [Farey edge](fermat_farey_edges_and_berggren_leg_fence_20261209.md). The same theorem performs the smaller 65 rehearsal: \((8,1)\) and \((7,4)\) give graphs on 130 vertices of diameters 9 and 8. For Fermat indices \(n\ge8\), the [near-axis restriction](fermat_farey_edges_and_berggren_leg_fence_20261209.md) proves that if an alternative exists its diameter is at least 8,672 shorter. The replay tests graph and Cayley distances and girth on 255 small primitive pairs, then verifies the large examples algebraically.

## 4. Why the five known primes are the right *inputs*

An ordinary odd cycle has degree two and chromatic number three. A connected covering onto a shorter simple cycle has degree dividing its length: local bijectivity propagates a single direction around the cycle. For a prime-length odd cycle there is no shorter such connected quotient. This supplies one exact meaning of a prime odd-cycle “ruler.”

Add the geometric requirement that the regular prime-sided cycle be constructible by quadratic steps (straightedge and compass). By [Gauss–Wantzel](https://uwaterloo.ca/pure-mathematics/sites/default/files/uploads/documents/barebones.pdf), this holds precisely if \(p-1\) is a power of 2. Primality then forces its exponent to be a power of 2, since \(x^k+1\) factors when \(k>1\) is odd. This selects the Fermat-prime problem from all odd prime cycles. The first five known inputs are \(3,5,17,257,65537\); only the 5-input has an exact cubic Moore completion. The five Platonic forms are another finite classification, obtained from the spherical flag-angle criterion in the [duality note](platonic_dual_five_mixed_pollock_ogg_20261209.md). Neither classification proves the size of the other.

There is a literal square-root/fractal chart for these five independent polygon scales. Modulo 2,
\[
 (1+x)^k=\prod_{i:\,k_i=1}(1+x^{2^i})
\]
for binary digits \(k_i\). Read the resulting 0/1 coefficients as a binary row at \(x=2\). The exponents in the product are all distinct by uniqueness of binary expansion, so the integer value is \(\prod_{i:\,k_i=1}F_i\) without carries. The first 32 Sierpiński rows therefore give the 32 subset products of the five known primes (31 nontrivial odd constructible side counts). This is an exact fractal reproduction of the known input deck, not an argument that a sixth prime cannot occur.

The genuinely ternary tree here is Berggren's on primitive Pythagorean triples (parent plus three children). Collatz residue packets and the planar unit-distance constraints of [Hadwiger–Nelson](https://arxiv.org/abs/1804.02385) can be compared as branching and compatibility questions, but they do not have this same tree or Moore metric. The transferable statement is narrower: **a marked second direction builds a cubic object; a distinct admissible choice of that direction creates a new graph with a detectable shorter route.**
