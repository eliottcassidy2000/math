# The 57-cell does not lift the Petersen folds coherently

Follow-up to [signed star cancellation](SIGNED-STAR-CANCELLATION.md). The new obstruction is to a two-sheeted **graph cover whose restrictions are the standard dodecahedral covers of the marked Petersen facets**. It is not a Moore nonexistence theorem.

## The 57-cell as a comparison in the 3 by 19 branch coordinates

Coxeter's 57-cell is the locally projective regular 4-polytope of type {5,3,5} with group PSL(2,19); see [Leemans and Schulte, §5](https://arxiv.org/abs/math/0606660). Its graph has degree six, not 57. The 57 vertices and 57 hemi-dodecahedral facets each split into three order-19 orbits. One coordinate chart uses A_i,B_i,C_i with i mod 19 and nine matchings:
- A to B: shifts 0,9,15.
- A to C: shifts 0,7,8.
- B to C: shifts 1,3,6.

The 84 unordered pair orbits in the 1596-pair coordinate ledger split into 9 edges, 45 pairs at distance two with unique routes, and 30 pairs at distance three. The intersection array is {6,5,2;1,1,3}. This is a sparse, real template for testing branch labels; it is not the induced graph on the neighbors of a Moore vertex, which would have no edges.

## A six-pentagon obstruction and a lower bound on failed facets

A two-sheeted graph cover is described after labeling each fiber by one bit per edge. A cycle returns to the same sheet if and only if its edge-bit sum is zero. On a Petersen facet, the standard [dodecahedral double cover](https://people.math.binghamton.edu/zaslav/Tpapers/petersen.pdf) requires return bit 0 on its six facial pentagons and bit 1 on its six other pentagons. In the projective-plane embedding the facial cycles bound disks. The other pentagons are precisely the noncontractible pentagons, whose lifts are decagons. Alternatively the parity classification follows by enumerating pentagons in the dodecahedron: its twelve pentagons are exactly its faces, projecting two-to-one onto the six facial pentagons below.

In the 57-cell, the 171 facial pentagons each lie in two facets; the other 342 each lie in one. The following six perimeter lists sum to zero as binary edge vectors. The first five are nonfacial, the last facial.
\[
(0,1,5,9,2),\quad(0,1,8,14,2),\quad(1,5,9,31,18),\quad
(1,8,14,42,13),\quad(1,13,42,31,18),\quad(2,9,31,42,14).
\]
Thus the prescribed return bits sum to 1 on a zero vector. The first five cycles belong respectively to facets 0,1,5,8,13; the last belongs to facets 20 and 25, so requiring any one of the latter two and the five former already contradicts the cover. By facet transitivity each translate of this six-facet set must meet the set of failed facets. The average intersection over all translates is 6 times the fraction of failed facets. Thus **at least ten of the 57 facets fail** in any two-sheeted graph cover under the marked dodecahedral test. No optimality is claimed.

Stronger in a different direction: the 171 facial vectors have rank 115 over F₂, exactly the dimension 171−57+1 of the graph's cycle space. Preserving just the facial return bits forces the **entire cover to split** as two copies. Proof: gauge all edges of a spanning tree to zero; any remaining edge closes a cycle, and its cycle bit is zero. This is a concrete example where all local sheets may be valid separately but there is no common sheet labeling that realizes them globally.

### Replay

Use row-major generators r0=(0,1,18,0), r1=(1,4,9,18), r2=(6,18,18,13), r3=(1,13,13,18). Products are matrix products mod 19, identifying M and −M by taking the first nonzero entry in 1..9. Enumerate from the identity using breadth-first right multiplication by generators in order 0,1,2,3. Number left cosets gH by first encounter in this enumeration, where H=⟨r1,r2,r3⟩. The neighbors of gH are gh r0 H for h∈H. The vertex sets of faces and facets are the distinct g⟨r0,r1⟩H and g⟨r0,r1,r2⟩H respectively, enumerated in the same group order. Enumerate a pentagon starting at its least vertex and retain the direction with second vertex smaller than the last. For the rank, number the 171 unordered edges and XOR-eliminate the 171 distinct facial edge masks. For the six-cycle certificate no rank calculation is required; classification uses only the indicated face and facet cosets and edge cancellation can be read off directly.

## The tournament signed pair grows at fixed offset

The fixed seven-vertex pair in the preceding note is not isolated. Take a core B with outgoing masks [738,908,849,85,163,270,178,300,89,504], low bit vertex zero. Place it in an ordinal join with a transitive prefix of size m and a final singleton. Add one apex, beating the prefix, losing to the singleton, and beating mask C of the core. For C=85,99,102 the four [shared-apex interface readings](../overnight_norm_and_selector_20261207/APEX-ORDINAL-PORTS.md) agree exactly at (42588,48015,66396,74898). On B plus apex alone their H values are 71213,71203,71243. Their differences are therefore preserved in every indicated ordinal exterior. Direct subset recurrence gives baseline 167243 at m=0, 563639 at m=1, 1339427 at m=2, 2891003 at m=3 and 5994155 at m=4. In the odd-cycle expansion a path through the apex that uses the prefix chooses a prefix subset, with 2^(m−1) of each parity except for removing the empty even subset when necessary; all terms are affine in 2^(m−1) for m≥1. The two values at m=1,2 then give
\[
H_m=775788\cdot2^{m-1}-212149,\qquad H'_m=H_m-10,\qquad H''_m=H_m+30 .
\]
This is a growing common starting-height family, not an arbitrary-height selector.

## Arithmetic: two more barriers to literal pairing

Near 3/4, all reduced denominators of the finite products are odd; two such products cannot add to 3/2. More quantitatively the reflection miss is at least 1/(2 lcm(P_1,P_2)). This leaves approximate, collectively weighted reflection open. A finite enumeration with at most six selected primes at radius 43/(4·1431655765·4295075717·170144250044399) found 658 left and 635 right addresses in 57 stars, but sums of 1/R divided by h about 0.108332 left and 0.176543 right, suppressing the common finite-head M_y. Removing the dominant star leaves near exact counts (152 and 153) and still a large weight difference (0.099649 versus 0.168272). At 0.9h the sign reverses. This is diagnostic only: bounded support does not approximate the limiting slope. Search from sorted prefixes using the drop bound \(1-\prod(1-1/p_j)\le m/p_{\rm next}\) for m primes remaining, then the exact interval for the final prime. For a six-prime search with this radius the five-prime gap forces the fifth prime above the zero-defect center; for two remaining primes the upper bound on absolute defect at a given fifth prime is a convex rational function, so discard ranges where it is less than one before primality testing.

For the last Fermat-prefix core D=1, A=4R=2³², retaining defect +1 after two primes demands \((p-A)(q-A)=A^2-A+1\). Both shifts must be positive: the final ratio has defect +1, and stripping the last prime shows the first appended prime must have positive prefix defect p−A. The Goldilocks number N=A²−A+1 is prime: N=(2³²−1)2³²+1 is a Proth number and modular squaring gives 7^((N−1)/2)=−1 mod N. The factor 1 forces one appended prime to equal A+1=2³²+1, which is composite. The analogous earlier gate at A=256 does allow the alternate 353,929 continuation because 97·673=256²−256+1. This excludes two-step +1 continuation from this particular core without assuming all defect-one addresses are Fermat prefixes.
