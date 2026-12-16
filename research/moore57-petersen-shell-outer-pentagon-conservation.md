# A Petersen seed forces exact outer pentagon conservation in degree 57

This tightens the earlier [Petersen residual spectral window](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/moore57_quadratic_tensors_20261125/OPTIMAL-55-DETOURS-AND-PETERSEN-SHELL.md) using the actual shell operator, not only the allowed interval for its spectrum. The [marked Petersen atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/24e01803ecfdf4529ea3d5e6df80b0a2a83b609c/abstract-concepts/petersen-pentagon-pollock-smooth-lifts-and-rule90.md) keeps these physical shell edges distinct from unmarked five-cycles. The base diameter-two identity is from [Hoffman and Singleton](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf). Everything here is conditional on a hypothetical diameter-two degree-57 Moore graph containing a Petersen subgraph; no Petersen existence assertion is made.

## Two coupled layers and the exact count

Each vertex outside Petersen has at most one neighbor in it: any two Petersen sites are already adjacent or have their unique common neighbor inside it. Write F for adjacency on the 540 first-shell vertices in ten 54-vertex fibers, D for adjacency on the 2,700 outer vertices, and B for the shell-by-outer incidence. For each outer vertex the diameter condition gives one shell neighbor in every fiber. Between fibers the shell neighbors form a perfect matching exactly when the two Petersen labels are nonadjacent, again by the unique-path condition. Thus F is a 6-regular cover of the complement of Petersen; B has row and column sums 50 and 10, and D is 47-regular.

Take the shell subspace of sum zero on each fiber. The diameter-two identity A²+A=56I+J gives BB^T=56I−F−F² there, which is at least 14I because F has operator norm at most 6. Its 530 dimensions therefore inject into the outer layer by B^T. The same identity gives DB^T=−B^T(I+F) on this subspace, so the coupled 530 outer eigenvalues really are −1−λ on the named shell spectrum. The other outer eigenvalues are 47 once and 7 and −8 with multiplicities 1,189 and 980: each of the 530 coupled blocks and nine nonconstant Petersen blocks consumes one 7 and −8 from the ambient multiplicities 1,729 and 1,520, and the three layer constants consume one each of 57, 7 and −8.

The removed fiber-constant shell spectrum is 6 once, −2 five times, and 1 four times (complement Petersen). Since F has no triangles or quadrilaterals, its traces at powers 1,2,3,4 are 0, 3,240, 0, 35,640. Expanding the fifth moment of −I−F yields
```
trace(D^5)+trace(F^5)
 = 47^5 + 1189·7^5 + 980·(−8)^5
   −540 −10·3240 −5·35640 −[(−7)^5+5+4·(−2)^5]
 = 217021680.
```
Both graphs have girth at least five, so this is ten times their total pentagon count. In particular
```
c5(D)+c5(F)=21,702,168.
```
At each shell edge there are five alternative neighbors at each end. An ordered choice of one from each side can give at most one pentagon through the edge, because the two chosen vertices have at most one common neighbor. Adjacent labels in the complement of Petersen have three common adjacent labels. For each of those three labels the corresponding pair of alternatives is in a single fiber; it has no common shell neighbor, since inter-fiber edges are matchings. Hence at most 22 pentagons per shell edge and c5(F)≤1620·22/5=7128. The resulting interval for the **outer** graph is
```
21,695,040 ≤ c5(D) ≤ 21,702,168,
```
strictly narrower than 21,694,124–21,711,223 from interval moment constraints. The new endpoints are necessary bounds, not claimed attainable.

## The identity has a vertexwise form

For outer site y let v=B e_y, the indicator of its ten shell contacts, and m_r=(D^r)_(yy). Let J be the all-ones matrix of appropriate size. The identities
```
D²+D−56I = J−B^TB,
DB^T = 10 J − B^T(I+F)
```
give the following local recurrence for r≥0:
```
m_(r+2)+m_(r+1)−56m_r
 = [22·47^r + 5·(−7)^r]/27 − (−1)^r v^T(I+F)^r v.
```
Indeed B^T B acts as 500 on outer constants, and v has constant component (1/54)1 on the shell. The remaining component is fiber-centered and transported by −I−F. No contacts of y are adjacent in F (triangle), and their F-neighborhoods in the shell are disjoint (quadrilateral). Thus v^TFv=0, v^TF²v=60. For r=0,1,2,3, substitution gives m_5=80352+v^TF³v. With S=N_F(supp v), each of the 60 sites in S belongs to exactly one contact, and every edge induced by S gives two directed length-three walks between contacts. Edges joining sites with the same contact would make a triangle. Therefore
```
number of outer pentagons through y = 40,176 + e(F[S]).
```
This gives an exact local check for a proposed outer adjacency matrix using only the visible shell and the ten addresses of y. A replay of the same recurrence for the fixed 5-cycle seed in Hoffman–Singleton checked all 20 outer sites against direct powers through order eight; each lies on one outer pentagon. The constants in that control use host degree 7, seed degree 2, five shell neighbors per fiber, and a 2-regular outer graph. The control does not establish the existence of a Petersen seed at degree 57.
