# A nonbipartite lift of the Gewirtz graph and a test for degree 57

**FINITE-EXACT.** The 56-vertex Gewirtz graph supports two explicit, nonisomorphic 280-vertex graphs of degree 12 and girth five. Each adjacent pair of five-vertex fibers induces a Petersen graph. All 630 quotient squares lift horizontally to 20-cycles. Both lifts have diameter three. Every vertex sees 1, 12, 132, 135 vertices at successive distances.

**CONDITIONAL.** If a degree-57 Moore graph admits the equitable pentagon partition of the previous work, then for each vertex of its 650-vertex quotient, at least 396 of its 594 nonneighbors must pass the disconnection test below. There is also an exact target of 74,250 fixed pentagon transports at *each* address. A hypothetical Moore graph can lack this partition.

The starting mechanisms are the [matching and affine criterion](../moore_recursive_tournament_encodings_20261130/README.md) and [the square/odd-cycle lift rule and two-bank obstruction](../moore_loop_insertion_tworegular_obstruction_20261203/README.md). The Gewirtz witnesses, component test and rooted fixed-address count extend those results. The proposed quotient parameters also appear in [Brouwer’s parameter table](https://aeb.win.tue.nl/graphs/srg/srgtab601-650.html).

## 1. The square equations and a working nonbipartite base

Put a pentagon on the addresses of each vertex of a simple triangle-free graph \(Q\), with edges of difference \(\pm1\) in \(\mathbb F_5\). Match adjacent fibers by \(f_{uv}(t)=s_{uv}t+b_{uv}\), where \(s_{uv}=2\) or \(3=-2\), and use the inverse map in the reverse direction. Such a link interchanges pentagon edges and diagonals. A quotient square must have slope 1 and nonzero offset to avoid a four-cycle upstairs. This is sufficient for girth five. A short cycle contained in one or two fibers is excluded by the pentagon or Petersen graph. With three or more fibers, a simple cycle of length at most four must project to a triangle or square after suppressing vertical steps and immediate reversals. A projected out-and-back using only horizontal steps retraces the same edge. A three-fiber projection with two such consecutive edges cannot close a simple four-cycle.

Give every edge a reference direction and write its forward slope as \(2(-1)^{z_e}\). The inverse introduces a further minus sign. On each square \(F\) this yields one binary linear equation

\[
\sum_{e\in F} z_e = \#\{\text{edges traversed against reference around }F\}\pmod2.
\]

Reflecting a fiber address negates its incident slopes. On a connected graph the group of these changes has binary rank \(|V|-1\). A consistent square system of rank \(r\) has \(2^{|E|-r-|V|+1}\) slope classes modulo reflections at labeled vertices. With the slopes fixed, the square offset is a linear form in the edge offsets over \(\mathbb F_5\). Each of these forms must be nonzero.

| Quotient | Vertices | Squares | Binary rank | Labeled slope classes | Exclusive component sizes on one shore, at every nonedge |
|---|---:|---:|---:|---:|---|
| \(K_{5,5}\) | 10 | 100 | 16 | 1 | empty |
| Clebsch | 16 | 40 | 24 | 0 | 3 |
| Gewirtz | 56 | 630 | 224 | 2 | 4, 4 |
| \(M_{22}\) | 77 | 6,930 | 539 | 0 | 12 |
| Higman–Sims | 100 | 28,875 | 1,000 | 0 | 16 |

Gaussian elimination retains explicit contradictions using 10, 12 and 17 square equations respectively. These certificate sizes make no minimality claim. The program constructs the last three graphs from the same 77 hexads, verifies their strongly regular parameters, and runs the test on all squares and nonedges. The existing designs and graph names follow the [Higman–Sims construction](https://aeb.win.tue.nl/drg/graphs/Higman-Sims.html).

Both Gewirtz slope classes admit offsets meeting all 630 inequalities simultaneously. [The certificate](voltage_gewirtz.json) supplies the 280 slopes and offsets in each graph. Breadth-first search from every lifted vertex gives the shell counts above. There are exactly three unreachable addresses within radius two per nonneighboring fiber, since the two common quotient neighbors give two distinct addresses. This accounts for all \(45\cdot3=135\) vertices at distance three. Both lifts contain 17,220 pentagons. The number through a vertex varies from 290 to 326 in the first and 283 to 324 in the second, distinguishing them even after forgetting the fibers.

In each case, horizontal loop transports generate all of \(\operatorname{AGL}(1,5)\). A square gives a nonzero translation, which generates the translation subgroup. An odd cycle gives a generator of the four-element slope group. Conjugating paths back to a common root preserves both properties. The centralizer of this action on five addresses is trivial. A permutation commuting with the translations is itself a translation, and commuting also with a map of slope 2 or 3 forces that translation to be zero. Thus horizontal covering automorphisms fixing the quotient are trivial despite full address transport. Other graph automorphisms can permute fibers.

### The square complex has integral first homology of order four

Attach a two-cell to every square of each of the four nonbipartite bases in the table. This square complex has \(\dim H^1(-;\mathbb F_2)=|E|-|V|+1-r=1\) in every case. The odd-walk parity character is nonzero, so it generates. A lift to \(\mathbb Z/4\) is precisely a square-flat slope class, by taking the discrete logarithm to base 2 in \(\mathbb F_5^*\). To test a further lift to \(\mathbb Z/8\), write the forward exponent as \(\ell_e+4t_e\), where \(\ell_e\in\{1,3\}\) is the certified exponent and \(t_e\) is a binary variable. On each oriented face the right side for the same binary matrix is now its signed sum of \(\ell_e\) divided by four, reduced modulo two. Both Gewirtz classes give a contradiction supported on 27 faces. A change of gauges modulo four lifts to a change of gauges modulo eight, so the two representatives exhaust the test.

These lift tests determine the 2-primary part. A separate exact integral calculation gives the entire first homology. Contract a spanning tree. The presentation has one generator per remaining edge and one signed boundary relation per square. Whenever a relation has coefficient \(\pm1\) on a generator, solve it for that generator, substitute it into the other relations, and remove the pair. For the Gewirtz graph, 225 generators reduce to one, whose surviving relations have coefficients in \(\{\pm4,\pm8\}\) with gcd 4. Thus \(H_1\cong C_4\). The same calculation leaves gcd 2 for each of Clebsch, \(M_{22}\) and Higman–Sims, so each has \(H_1\cong C_2\). For \(K_{5,5}\) it eliminates all generators. These are integral abelian invariants; the full fundamental groups have not been computed here.

## 2. Why the disconnected exclusive-neighborhood test works

**PROVED under the stated hypotheses.** Let \(Q\) be triangle-free and strongly regular with parameters \((v,k,0,\mu)\), and suppose it admits slopes in \(\{2,3\}\) whose product is one around every square. For nonadjacent \(x,D\), form the bipartite graph \(J(x,D)\) on

\[
N(x)\setminus N(D)\quad\text{and}\quad N(D)\setminus N(x)
\]

with the original edges between those two sets. Each shore has \(k-\mu\) vertices, and each vertex has degree \(\mu\). Indeed, a point on either shore is nonadjacent to the opposite center, and its common neighbors with that center cannot belong to the shared neighborhood by triangle-freeness.

Fix \(x\) and put \(R=V\setminus(\{x\}\cup N(x))\). Define \(g_a=s_{xa}\) for neighbors of \(x\), and \(g_D=s_{xa}s_{aD}\) for \(D\in R\), using any common neighbor \(a\). Square flatness makes the latter independent of the choice. For every directed edge \(DB\) inside \(R\), let \(h_{DB}=g_Ds_{DB}/g_B\). It is 2 or 3 because \(g_D,g_B\in\{1,-1\}\). Reversing that edge swaps 2 and 3. If \(B,C\in N(D)\cap R\) share a neighbor \(a\in N(x)\), the square \(D,B,a,C\) yields \(h_{DB}=h_{DC}\). Hence the sign out of \(D\) is constant on each component of \(J(x,D)\).

Call \(D\) pure if all its outgoing signs in \(R\) agree. The pure 2 vertices and the pure 3 vertices each form an independent set, since the sign reverses across an edge. Thus the combined number of pure vertices is at most \(2\alpha(Q[R])\). Every other vertex requires disconnected \(J(x,D)\). This test uses slopes alone, before any offset search.

For \((650,55,0,5)\), the nonprincipal adjacency eigenvalues are 5 and \(-10\), from \(A^2+5A=50I+5J\). The 594-vertex graph on \(R\) is 50-regular and its least eigenvalue is at least \(-10\) by extending a Rayleigh vector by zeros. If an independent set has size \(a\), its centered indicator gives \(-50a^2/594\ge-10(a-a^2/594)\), so \(a\le99\). Consequently at least \(594-2\cdot99=396\) second neighbors must have disconnected exclusive-neighborhood graphs, for every root. Equivalently this holds at a minimum of 128,700 of the 193,050 unordered nonedges. The proof is unchanged for any such quotient admitting square-flat slopes, independent of its intercepts.

For the Gewirtz graph, every exclusive-neighborhood graph consists of two 8-cycles. In both slope fields all 45 second neighbors of every root are mixed. The two components receive opposite signs. This distinguishes the Gewirtz experiment from the connected exclusive-neighborhoods of the other nonbipartite graphs in the table.

### A Latin square at the smallest possible disconnected component

Under the full degree-57 matching hypothesis each exclusive component has at least six vertices on *each* shore. Five would force \(K_{5,5}\), and two of its vertices on the first shore would share all five opposite vertices as well as \(x\), exceeding \(\mu=5\). Thus a mixed orientation divides the 50 vertices on each shore into pieces of size at least six.

The offsets refine this size constraint. Color an exclusive edge \(aB\) by the image of address 0 under the three-link map \(x\to a\to B\to D\). At \(a\), two edges of the same color would give colliding two-step routes between the fibers at \(a,D\). At \(B\), cancelling the common last link would give colliding routes between \(x,B\). Each vertex therefore sees all five colors exactly once. The bipartite graph is always abstractly 5-edge-colorable. What is forced here is the *specific* coloring from the shared affine addresses, compatible with all other center pairs. Within each component the triples of links have common slope, so changing the starting address shifts its five colors uniformly.

A component with six vertices per shore must be \(K_{6,6}\) minus a perfect matching. Arrange its edges on a six-by-six board and put a sixth symbol in the six missing slots. This gives a Latin square of order six whose missing-slot matching can be made its constant diagonal. This is a concrete local array for testing a prospective quotient. Existence of an abstract Latin square does not ensure compatible matchings across the quotient.

## 3. Exact trace and the local degree-57 address budget

**PROVED.** For any triangle-free base with the admissible affine links of section 1, writing \(c_j\) for the number of undirected simple \(j\)-cycles gives

\[
c_5(\widetilde Q)=|V(Q)|+10|E(Q)|+10c_4(Q)+c_5(Q).
\]

Classify a pentagon by the number of horizontal matching steps. Zero steps give one fiber cycle per vertex. Two steps lie within a Petersen graph, which contributes ten mixed pentagons beyond its two fibers. One or three steps cannot give a closed quotient walk in a triangle-free graph. Four steps project to a square because an out-and-back walk has identity transport and cannot be closed by one vertical step. Conjugating its nonzero translation across an edge multiplies the translation by \(\pm2\), exchanging address differences \(\pm1\) and \(\pm2\). Exactly two of its four fibers can supply the closing vertical edge, and each supplies five pentagons. With five steps the quotient walk is a simple pentagon. Its affine transport fixes exactly one address.

For a fixed lifted vertex above \(x\), the zero- and two-step contributions are \(1+5k\), by Petersen symmetry. A quotient square through \(x\) supplies three pentagons through that vertex when \(x\) can supply a vertical closing edge, and two otherwise. Each of the two possible vertical-edge fibers contributes one visit to each address at an unmarked fiber, and two at its own. The remaining pentagons count quotient pentagons through \(x\) whose transport fixes this *particular* address. In a complete five-matching family between two nonadjacent fibers the five offsets exhaust \(\mathbb F_5\). The ten unordered pairs of paths therefore give five differences of type \(\pm1\) and five of type \(\pm2\), also when the square is based at the starting fiber because its two-step slope is \(\pm1\).

Under the degree-57 partition hypothesis, \(x\) belongs to \(594\binom52=5,940\) squares. Half are vertically closable at \(x\), so these contribute 14,850 through every address. The 50-regular second neighborhood of \(x\) has \(594\cdot50/2\) edges. Each yields \(5^2\) quotient pentagons through \(x\), choosing one of five distinct intermediate vertices on either side. Thus 371,250 quotient pentagons have a fixed address at \(x\). A Moore graph has \(57\cdot56^2/2=89,376\) pentagons through each vertex. Subtraction forces, *at each of the five addresses*,

\[
89,376-1-275-14,850=74,250.
\]

This is an additional way to test proposed link data. It expresses a consequence of a complete Moore construction and supplies no independent sufficiency claim. The two Gewirtz lifts already show why the total fifth trace loses information that the rooted fifth traces retain.

## 4. A geometric obstruction and a construction boundary

**PROVED.** No nonbipartite triangle-free Cayley graph of an elementary abelian 2-group with distinct nonzero generators supports the square-flat slopes above. Represent an odd closed walk by its word of involutive generators. In the doubled word, interchange adjacent different letters along commuting squares until every identical pair cancels. Square flatness would force the doubled walk to have slope 1. Its single odd loop has slope 2 or 3, whose square is \(-1\). The Clebsch graph is the folded 5-cube instance. The obstruction concerns the exact integer order of the loop after imposing the square relations.

Conversely, on a product of cycles of lengths at least five put one constant forward affine rule \(f_j(t)=s_jt+(1-s_j)u_j\) in each coordinate direction. For at least two directions this gives admissible squares exactly when their fixed addresses \(u_j\) are pairwise distinct. The square is a commutator of two affine maps. Its slope is 1 and its offset vanishes precisely when their fixed points agree, since the difference of the two composites is \((1-s_i)(1-s_j)(u_i-u_j)\) up to sign. Hence five coordinate directions fit in this translation-invariant recipe. If any cycle is odd, the quotient is nonbipartite. The verifier also constructs the 175-vertex lift of \(C_5\square C_7\). The Gewirtz examples impose the additional strongly regular neighbor condition and solve all their offset inequalities together.

**Reproduce** with `python3 05-knowledge/results/petersen_golden_seams_20261203/voltage.py`. The script regenerates the designs, equations, contradiction certificates, explicit lifts, fifth-cycle counts and all-vertex distance distributions from the standard library.
