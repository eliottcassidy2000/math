# The 3–4–5 square-sum carrier, odd-shell primes, and a degree-25 Euler clock

Dec 18, 2026. Follow-up to Eliott's correction: use the repository's *actual* old constructions as the starting point, not generic numerology. [September odd-square brackets](https://github.com/eliottcassidy2000/math/commit/4e8f39478a1b5b3cddd3c3374d3512f05324569f), [escape sets and square-sum lane](https://github.com/eliottcassidy2000/math/commit/a754aac33ebcc827b6dc3907491aec5800a210fd), [September lead reflection III](https://github.com/eliottcassidy2000/math/blob/211ab1a1c1d1cbc2ab1515142c6c22de5836fdeb/05-knowledge/results/collatz_mod6_20260922_lead_reflection3.md) and [October 12→25 census](https://github.com/eliottcassidy2000/math/blob/211ab1a1c1d1cbc2ab1515142c6c22de5836fdeb/05-knowledge/results/monster_levels_square_sum_7_21_20261022.md). The new paper is [Henriksson §3](https://hexagonmath.org/pdf/2612.03876v1), with degree-25 denominator 1-tX+tX^24-X^25. All results below are exact finite or arithmetic constructions; they do not depend on the paper's analytic claim.

## 1. The odd-square primes are exactly the anchors of the twelve-node forest

Set B_m=((2m−1)^2,(2m+1)^2]. A prime has a larger integer multiple in its own odd-square bracket precisely when 2p lies in it (2p is the smallest larger multiple). From m>=3, 2(2m−1)^2>(2m+1)^2; the only possibilities are p=2,3 in B_1 and p=11 in B_2. This is the exact sense of the archived {2,3,11} theorem. The strict multiplicand rule with distinct cofactors releases 2 and 3 together at 6 and 11 at 22; the excluded diagonal matters.

Let Q_N have vertices 1..N and an edge iff their distinct sum is square. Q_12 is a forest of three paths, with the following *canonical primitive anchors* selected by the odd-square theorem:

    anchor 2:   2-7-9                  (3 vertices, 2 edges)
    anchor 3:   8-1-3-6-10             (5 vertices, 4 edges)
    anchor 11:  12-4-5-11              (4 vertices, 3 edges)

Each exceptional prime lies in a different component, so those arithmetic exceptions are a complete set of forest integration constants. Orient old edges outward from their anchors. The usual rooted incidence coordinate map f↦(root values, directed edge differences) is an integer isomorphism Z^12→Z^3⊕Z^9: integrate along the unique path from the named root. No choice of outside height is needed.

Attach just the archived reflected vertices 16,17,18 via the square-25 map:
    16=25−9, 17=25−8, 18=25−7.
On the induced marked forest P, not the entire Q_18, the new component vertex counts by anchors 2,3,11 are 5,6,4, so edge counts are 4,5,3, a permutation of the original node counts 3,5,4. **The requested node-to-edge switch is a literal integer encoding**, not merely equality of the three numbers. Send f on the twelve original vertices to twelve edge differences in P by extending f as
    f(16)=f(9)+f(2),
    f(17)=f(8)+f(3),
    f(18)=f(7)+f(11).
The nine old oriented edge differences and the three added edge differences recover f exactly. The new edge 7→18 carries anchor 11 from the otherwise unextended four-vertex path; this cross-component mark is mandatory if root names are to survive. The map has determinant ±1: rearrange rows into the standard rooted forest incidence coordinates and eliminate along each root-to-leaf chain. The graph retains the Pythagorean sizes by changing from vertices to edges, while the integer address map says *which* root is carried across the seam.

## 2. Why the square 16 really contains the three-prime clock

The archive's edge-addition formula s(n)=floor(sqrt(2n−1))−floor(sqrt(n)) gives exactly 9 edges at Q_12 and 16 at Q_16. Q_15,Q_16,Q_17,Q_18 are connected and unicyclic with the same unique pentagon
    1-3-6-10-15-1.
Its successive square labels starting at 1 are 4,9,16,25,16; the square-25 edge (10,15) closes the unique cycle when 15 arrives. This is visible directly in the 16-edge census.

Split the pentagon at the unit 1 and the first strict factor-release product 6. The short section 1-3-6 passes through the exceptional prime 3 and has length 2; the other section 6-10-15-1 has length 3. The Q_16 graph has 11 bridges (16−5), precisely
    (1,8),(2,7),(2,14),(3,13),(4,5),(4,12),
    (5,11),(7,9),(9,16),(11,14),(12,13).
Thus 16=2+3+11 is a decomposition into two named arcs and the bridge register, where the three lengths are exactly the three primes singled out by the prior odd-square bracket rule. The two arcs have a genuine geometric carrier, and the bridge register is not another simple path. Keep its named edges as a separate ordered register; no claim that they occur consecutively in one physical Hamilton path.

The 15-chain in the archive ends at 8 and 9. Reflected 16 and 17 extend its ends through new bridges; 18 reflects the interior 7 and creates a third degree-one port, preventing a Hamilton path at 18. The edge count still grows one at a time, so the node→edge conversion alone loses the distinction between extendible end and blocked interior. Marking the ports restores it.

## 3. Realize a 25-state orthogonal Euler clock on the actual edge banks

Keep two separately marked copies of edge-coordinate sets: the nine edges of Q_12 and the sixteen edges of Q_16, even where labels agree. Their direct sum is exactly dimension 25=9+16. Order the second bank by the 2-edge and 3-edge pentagon routes and then the 11 named bridges (any fixed order there). We now have four blocks of lengths 2,3,9,11, total 25.

General clock lemma. For lengths l_1,...,l_r>0 and a real orthogonal r×r matrix S, give each block a chain of l_i orthonormal coordinate states. Shift on each chain internally and scatter the last states to the first states using S. The operator U is orthogonal: all internal images are distinct orthonormal vectors and the remaining r columns are S on the span of the first states. Its marked determinant is
    det(I-XU)=det(I_r-S diag(X^l_i)).
Indeed eliminating the internal chain columns leaves precisely the displayed end-to-end map (equivalently expand the determinant by cycles). All local denominator roots lie on the unit circle, and its degree is sum l_i. Thus we have the *same local orthogonal architecture* as Henriksson, with the actual square-sum register lengths instead of arbitrary plain labels. No assertion that the analytic correction lemma persists with a different local denominator.

Group the Q_16 packet into one 16-state chain. The two-port switch
    S_t=[[t,sqrt(1-t²)],[sqrt(1-t²),−t]]
produces
    P_t^square(X)=1−t X^9+t X^16−X^25.
At t=0 it is exactly the same 25-cycle factor 1−X^25 as the paper. Move the same switch from the 9|16 seam to the 1|24 seam of the common ordered cyclic register and recover Henriksson's P_t=1−tX+tX^24−X^25 exactly. The two architectures are conjugate at t=0, but their marked first visibility differs: the paper sees the first coefficient whereas the square-seam sees exponent 9. The switching location is not an irrelevant counting mark.

The paper's zero ratio 9/16 is now the ratio of the two actual edge-clock lengths. In the four-block router, 11=2+9 is also a genuine equal-time collision: paired routes of lengths (2,9) and the singleton bridge register have exactly the same loop length. The subset coefficients at 11 and its complementary exponent 14 are the only collisions among the sixteen subsets of (2,3,9,11). An explicit spectrum-blind pair: make the 2- and 9-packets a signed two-cycle with product +1 and the 11-packet a negative singleton, keep 3 positive. Interchange the product sign with the sign of the 11-packet. Both resulting orthogonal routers have
    det(I−XU)=(1−X^3)(1−X^22),
but the sign on the named 11-bridge return is opposite. One named return sign distinguishes them. This connects the exceptional primes and the source's actual Euler-factor comparison to a concrete common-lattice/mark obstruction.

Even the two vertical bounds of the source rectangle can be generated from this block ledger. Let a=9,b=16,c=11. The shorter projective comparison is c/(a+c)=11/20 (length 20=9+11). Its difference from a/b is exactly
    (a(a+c)−bc)/(b(a+c)) = (81−77)/320 = 2²/320 = 1/80.
Reflection about a/b yields 23/40=(25−2)/(2(9+11)). Thus the rectangle 11/20,9/16,23/40 can be read as two rational boundary marks around the 9|16 seam; the cross determinant is the smallest bracket prime squared. This is an exact constructed ratio dictionary. The analytic paper chooses these bounds for estimates; our dictionary is an additional realization, not an explanation asserted by its author.

## 4. The 119/80 equation constant, aliquot 25, and the twelve-node square

At the square switch's negative endpoint
    P_(-1)^square=(1+X^9)(1−X^16),
and the reciprocal coefficient at X^k is
    (-1)^k R(k),  R(k)=# {(u,v)>=0 : 9u+16v=k}.
Sign is (-1)^u=(-1)^k because 9 is odd and 16 even. The first coincident exponent is lcm(9,16)=144=12², so the 12-node forest's squared dimension is the first double-representation threshold.

For coprime 9,16 the largest nonrepresentable integer is 9·16−9−16=119. We give the actual labeled gap correspondence, not just the Frobenius formula. All positive gaps have a unique expression
    k=144−9i−16j>0,  1<=i<=15, 1<=j<=8.
Indeed reducing a putative representation modulo 16 fixes u uniquely in [0,15]; if v is negative, put i=16−u,j=−v, which produces the displayed formula. Conversely a nonnegative representation and the displayed positive formula would give 9(i+u)+16(j+v)=144, forcing both positive summands to be at least 144 by coprimality. Distinct pairs give distinct signed differences. The reflection (i,j)↦(16−i,9−j) negates the difference, with no zero pair, so exactly 60 of 120 positions are gaps. Folding each pair to j<=4 identifies the gap set explicitly with a 15×4 rectangle.

This is also a concrete {2,3,11} product space: write i−1=5a+b with 0<=a<3,0<=b<5, and j−1=2c+d with 0<=c,d<2. Send the folded pair to (a+1,c+1,2b+d+1), a product of the three nonzero vectors of F2² and the units of F3 and F11 (use binary encodings 01,10,11 for a+1). This is a reversible labeled bijection of the gap set to a 3×2×10 carrier. Its cardinality is the signed divisor transform of the user's 2²·3·11:
    T(132)=(2²−2+1)(3−1)(11−1)=60.
The archived signed Euler calculation [previous report](https://github.com/eliottcassidy2000/math/blob/18e6a47706bda42ed3bfa81c5de771b441bb3d30/research/fermat-henriksson-selberg-programmable-zero-lines-signed-aliquot-microcosm.md) now has a direct lattice gap interpretation. The bijection preserves named coordinates and cardinality; it is not asserted to intertwine the multiplicative group laws.

At k=119 the ordinary aliquot is 1+7+17=25. This has a *graph realization beyond number equality*. The two-edge path 1−8−17 in Q_17 has square sums 9 and 25. Collapsing its two terminal labels by addition gives 18, and its partner 7 lies on the square-25 scar edge 7−18 in Q_18. The divisors {1,7,17} of 119 are thus exactly those two summed terminals and the marked scar partner. The number 119 appears in Henriksson's nested Cauchy radius 119/80; in the graph clock it is independently the exact last missing exponent. Its appearance as a radius is not needed for the clock proof.

There is a general square-sum/aliquot operation. For squares x=u², y=v² with x+y=w² and gcd(u,v)=1, put p=x−2, q=y+1. If p,q are distinct primes, the path 1−(x−1)−q has sums x,w², and the endpoint sum q+1 is the w²-partner of p. Thus the ordinary aliquot of pq is w². The largest gap xy−x−y of the (x,y) clock equals pq exactly when y=2x−2. This is the same Pell cut where the new-square jump in Q_x's new-edge count cancels the loss of its lower boundary square. The 3–4–5 data are the first nondegenerate simultaneous instance. A scalable next question is the simultaneous Pell system v²=2u²−2, w²=3u²−2. For v>0 solutions to the first follow u'=3u+2v,v'=4u+3v from (1,0): inverse steps reduce all u>3 and the boundary is (3,4). Checked the first 128 Pell rungs with exact integer square roots; only (1,0,1) and (3,4,5) have square w². This is a finite check, not a uniqueness proof.

At the positive switch endpoint (1−X^9)(1+X^16), the two k=144 representations have *opposite* signs instead of the same sign. Writing u0=9k mod16 in [0,15], v0=(k−9u0)/16, representability determines R(k)=max(0,1+floor(v0/9)). Since shifting k by 144 adds 9 to v0 and one to R(k), the negative-switch coefficient grows by (-1)^k every 144 steps. The positive-switch coefficient alternates between its old nonzero value and zero as the count parity flips, and has exact period 288. The latter period is also lcm(9,32), the root-order clock. Thus the same structural packet carries two different arithmetic behaviors, one with a double root at −1 and one with all roots distinct. The degree stays 25 while one sort of multiplicity is frozen or forgotten. A global arithmetical comparison must retain these cycle marks, not just tournament size.

## Reproduction

Q_12 edges: (1,3),(1,8),(2,7),(3,6),(4,5),(4,12),(5,11),(6,10),(7,9).
Q_16 = these plus (1,15),(2,14),(3,13),(9,16),(10,15),(11,14),(12,13). Census verified directly using integer square sums. The 16-edge graph has the five-edge cycle above and 11 bridges. The added forest edges are independent of this Q_16 whole-graph register, and shared coordinates are stage-marked. All 60 integer gap pairs folded to 60 distinct product triples by the explicit radix recipe. The 128-rung Pell scan uses exact integer arithmetic, not floating-point approximations.

These constructions deliberately blend the equation constants with their numeric echoes *through specified maps*: odd-shell primes select the forest roots, the node-to-edge map is unimodular, the square partition supplies the lengths of an orthogonal clock, and the signed divisor count is the gap lattice of the new local factor. Full Selberg-class analytic continuation for these modified denominators, actual Dirichlet GRH, Collatz, and a universal arithmetic shtuka are not asserted.
