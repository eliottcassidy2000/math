# A connected Petersen deletion forces every other deletion to split

The [one-seam law](https://github.com/eliottcassidy2000/math/blob/514285354e3a1799a0263b5833a766f01ebb2930/research/paley-nine-petersen-seam-and-vertex-degree-laws.md) is a marginal of the uniform spanning tree of KG(6,2). Deletions are named by the six symbols: delete all duads containing that symbol. Write C_b for the number of components of the induced forest after deletion b.

**Joint obstruction.** At most one C_b can be 1. In fact, conditional on C_a=1, every other C_b is at least 3, and for each fixed b different from a its exact distribution is
```
C_b = 10 - Bin(3,3/5) - Bin(4,1/2),
```
with the two terms independent. Hence the probability some deletion remains connected is exactly 6(2/3)^4(2/5)^5, not the probability from six independent trials.

## Why the other deletions split

Condition on the a-avoiding Petersen being connected. Its nine internal tree edges are a uniform Petersen tree. Each of the five outer vertices ax then attaches as a leaf, independently to one of six allowed duads yz, where y,z differ from a,x. For deletion b different from a, let J_b count tree edges entirely inside the common KG(4,2) and let L_b count surviving leaf attachments. The ax leaf survives only for x different from b, and three of its six neighbors avoid b. This gives L_b ~ Bin(4,1/2), independent of J_b. The common KG(4,2) is exactly a three-edge matching. No endpoint of one matching edge is adjacent to an endpoint of another in the Petersen: the underlying pairs are on the same four labels and any such cross pair intersects.

For a uniform spanning tree, the multiaffine inclusion law on an edge set has kernel K=E^T L^+ E, with signed incidence columns E, by the weighted matrix-tree theorem. For Petersen adjacency A, the eigenvalues on constants-perpendicular are 1 and -2; on that space L^+=(4I+A)/10. Thus the restriction to the three common edges has diagonal 3/5 and all cross entries zero. This proves J_b ~ Bin(3,3/5), actually with independent inclusion bits, and proves C_b=10-J_b-L_b. The lower bound 3 is attained with probability (3/5)^3/16 for each specified b.

**All five together.** Each edge of the internal Petersen tree belongs to exactly one of the five common matchings: its two disjoint duads use four of five labels and omit b. A leaf choice ax→yz contributes at the two labels omitted from {x,y,z} in the five-label ground set V. Hence the conditional multivariate PGF for the surviving *edge counts* 10-C_b is
```
 [tau(P; z) / 2000] *
 product over x in V of [ (sum over {b,c} subset V minus {x} of z_b z_c) / 6 ],
```
where tau(P;z) is the spanning-tree polynomial with each internal edge weighted by its omitted label. In particular the five C_b sum to 31. Without any conditioning the six C_b sum to 32, because each edge of KG(6,2) is internal to exactly two deletions. The finite sharp minimum-of-five census, conditional on C_a=1, has counts 1,045,350 / 5,785,740 / 8,032,080 / 688,830 at respective values 3 / 4 / 5 / 6, out of 15,552,000. To reproduce, enumerate the 9-edge acyclic subsets of the 15 Petersen edges, record the five omitted-label counts, and multiply each record by the five six-term leaf factors above. This also gives all 46 sorted five-component profiles.

## F=U+S identifies a different, literal six-edge seam

Use the archived [divisor-to-duad table](https://github.com/eliottcassidy2000/math/blob/514285354e3a1799a0263b5833a766f01ebb2930/05-knowledge/results/trijection_reset_20261020/arithmetic.md#5-the-ten-letter-geometric-map-has-an-exact-symmetry-obstruction) in the connected Petersen. For distinct p,q,r the proper divisors of p²qr split as the seven squarefree entries and the three excess prime copies. The three atoms and three excess values are respectively Ui=0i and Ni=∞i for i in {P,Q,R}: the map from each atom to its tagged copy is p*lcm(p,ell). On those six duads the exchange is a literal C6: Ui is adjacent to Nj iff i≠j, whereas the copy edge Ui—Ni is absent. The other four divisors are the hub 0∞=pqr and the three spokes Xi (duads on P,Q,R omitting i). Each Xi is adjacent exactly to Ui, Ni, and the hub. This is transport through the marked archived dictionary, not an identification of exchange with divisibility or of copy swap with arithmetic complement.

If Y counts the edges of the C6 used by the connected uniform Petersen tree, then
```
Y = Bernoulli(4/5) + Bin(2,1/2) + Bin(2,9/10)
```
independently. Thus the chance the labelled tree uses none of the edges offered across the two atom layers is 1/2000. There is exactly one zero-use tree: the three hub edges and all six spokes to the two layers. At the opposite extreme Y≤5 because a tree cannot include a full cycle.

Proof: let L be the ordinary Petersen Laplacian and B the C6 Laplacian extended by zero. The nonzero eigenvalues of L^(-1/2) B L^(-1/2) on constants-perpendicular give the binomial factors. Under U↔N, the antisymmetric space has L=2I+J and B=I+J, giving 4/5 on constants and 1/2 twice. In the symmetric space, B acts as 3 on the two standard U=N directions (zero coordinate sum), and vanishes on all label-constant directions and on the Xi and hub coordinates. On each standard direction, the L equations are (4u−x, 3x−2u); eliminating x gives 10u/3. The remaining two eigenvalues are therefore 9/10. The sequence of tree counts at Y=0,...,5 is 1,24,198,652,801,324, independently checked by direct enumeration.

This separates three cuts that would be conflated by the numerical decompositions alone: a Petersen deletion, the common matching of two deletions, and the prime-copy C6 inside one connected Petersen. It is also a concrete common-frame counterexample: two identical marginal seams cannot both realize their individually possible optimum, even though the two layers within the fixed seam have a genuine transfer-current factorization. No claim is made about unmarked topologies or a geometric absolute shtuka.
