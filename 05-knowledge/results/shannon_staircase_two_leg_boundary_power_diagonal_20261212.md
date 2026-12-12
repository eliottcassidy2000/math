# The two-step staircase, a rigidity result for consecutive power sums, and odd/even boundary geometry

The common operation here is adding two layers while retaining the boundary labels. It is exact for the triangular support and for tournament degrees. For power sums it predicts a correction, not another consecutive identity.

## 1. Legs versus hypotenuse, cell by cell

Let S_n be the nonnegative lattice pairs with i+j<n. Inside S_(n+2), the translate S_n+(1,1) leaves the bottom row and left column, with the common corner counted once: (n+2)+(n+2)−1=2n+3 cells. Keeping S_n unshifted instead leaves the two outer diagonals, of sizes n+1 and n+2. There is a literal bijection: (i,0) maps to (i,n+1−i) on the outer diagonal, and (0,j) with j≥1 maps to (j−1,n+1−j) on the inner diagonal.

The labels (i−1,n−j) for 1≤i<j≤n identify the strict tournament board with S_(n−1). Adding two vertices gives two n-edge fans and their common new edge, hence 2n+1 new bits. These are two cuts of the same support, not weighted identities for arbitrary cell weights.

## 2. The consecutive diagonal (k,k,k−1) ends at the Pythagorean row

Given offsets −n,...,0 on one side and +1,...,+n on the other, let the pivot be m and step d>0. For a power k the difference is
```
D_(k,n)(m,d)=m^k − 2 sum_(odd j≤k) binom(k,j) m^(k−j) d^j S_j,
S_j=1^j+...+n^j.
```
The sign comes from reflection over the pivot. At k=1 the equality pivot is d n(n+1) and at k=2 the positive pivot is 2d n(n+1). These give the supplied consecutive families for every n, with n=1 giving the primitive (3,4,5) square row at d=1.

**Theorem.** For every k≥3, no positive rational arithmetic progression of 2k−1 terms has its first k kth powers sum to the last k−1 kth powers. The qualifier *consecutive in a common arithmetic progression* is essential.

**Proof.** Put n=k−1 and x=m/d. The polynomial D_(k,n)(x,1) is monic with integer coefficients, so a rational root is integral. Its positive root is unique, since dividing by x^(k−1) gives x−A minus positive decreasing terms, where A=k n(n+1)=k²(k−1). Write x=A+delta; delta>0. The j=3 term at A is
```
c=2 binom(k,3) S_3/A²=(k−1)(k−2)/(12k)=(k−3)/12+1/(6k),
```
because S_3=S_1². The other terms, even evaluated at the smaller A, have total
```
sum_(odd j≥5) 2 binom(k,j) S_j/A^(j−1)
 <= sum_(odd j≥5) 2 k^(4−j)/j! < 1/(59k).
```
The first term of the bound is 1/(60k); each successive ratio is at most 1/(42k²). Thus delta<(k−3)/12+1/(5k), which is less than (k−3)/12+1/12 and also less than k/8. In the other direction the cubic term alone gives delta≥c(1+delta/A)^−2≥c−2c delta/A. Here 2c delta/A<1/(48(k−1))<1/(6k). Hence
```
(k−3)/12 < delta < (k−3)/12+1/12.
```
No integer lies strictly between those successive multiples of 1/12, so x cannot be integral. This rules out translating or rescaling the consecutive rows to reach the higher diagonal. It does not rule out skipping bases.

**Skipping bases restores the pattern immediately.** The following rows minimize the largest base among all-positive, pairwise-distinct bases on both sides (ties allowed), by the finite enumeration below:
```
1³+5³+9³ = 7³+8³                       = 855
2⁴+3⁴+5⁴+12⁴ = 4⁴+9⁴+11⁴              = 21458
1⁵+5⁵+10⁵+13⁵+14⁵ = 8⁵+9⁵+11⁵+15⁵    = 1012243
```
They are primitive because a common factor would give a smaller highest base. Exact search: for increasing bound B, tabulate sums of all (k−1)-subsets of [1,B] with their complete lists of witnesses. Enumerate k-subsets and keep a match only if the two subsets are disjoint. Start B at 2k−1; the first successful bounds were 9,12,15. This finite search makes no claim that those bounds form a continuing arithmetic progression, or that the analogous equal-sums diagonal exists for all k.

## 3. Odd and even tournaments: a canonical seam

Deleting a marked vertex of a regular tournament on 2m+1 vertices leaves a near-regular tournament on 2m, with m vertices of outdegree m and m of outdegree m−1. Conversely this degree rule forces every arc connecting the new vertex, so there is an exact bijection with a named missing vertex. Odd and even sizes should be distinguished before passing to a normalized large-size statistic, even though this boundary degree difference is only O(1/n) after normalization.

There is also an exact two-step extension of an odd regular tournament. Name the new vertices a,b and first fix a→b. Each old vertex must beat exactly one of a,b to retain regularity. Precisely m old vertices are beaten by a, because a already beats b; the rest are beaten by b. Therefore there are binom(2m+1,m) extensions with that chosen seam, and twice as many with the seam free. The two L-shaped fans are complementary and need one extra boundary bit. This is an exact enumeration on marked regular boards, not the distribution of all large tournaments.

## 4. The one-edge excess has two torus realizations, not two planar duals

The planar edge budgets are 3v−6 for a simple planar graph and 2v−4 for a simple bipartite planar graph. K5 and K_(3,3) each exceed its applicable budget by one. They both fit on the torus (see the primary [orientable-embedding paper](https://orca.cardiff.ac.uk/id/eprint/132615/)), but their natural periodic models use different local cells:
- K5 is the quotient of the square grid by the kernel of (x,y)→x+2y mod 5. Its neighbors are the four nonzero residues; the translates of boundary (0,1,3,2) give five square faces. Squares are indexed by the same quotient, and their adjacency is again K5, giving a toroidal self-dual map.
- K_(3,3) is the quotient of the hexagonal honeycomb with two vertex types A,B, using (x,y)→x+2y mod 3 on each type and offsets 0,e1,e2 for the three A-to-B edges. Every A sees all three B. A standard hexagon survives with six distinct vertices; there are three hexagonal faces, and their dual is a triangular multigraph, not K5.

Thus there is a meaningful pair of graph-geometric frames (same genus, different face parity rule), but no literal planar duality. A torus metric uses wraparound; these embeddings do not establish unit-distance realizations in the plane or a Hadwiger–Nelson bound.

## 5. Where the infinite ternary picture is exact

Degree-two Moore graphs of larger diameter are the odd cycles: r steps each way from a root give 1+2r distinct vertices. Odd and even cycles have the same infinite local path limit; the parity obstruction lives at closure, not in any fixed window. This is the clean analogue of why normalized size limits can lose a marked parity seam.

For primitive Pythagorean triples, use the slope t=u/v>1 with coprime, opposite-parity parameters and legs u²−v²,2uv. The three maps
```
A(t)=2−1/t, B(t)=2+1/t, C(t)=t+2
```
land respectively in (1,2),(2,3),(3,∞). On pairs they send (u,v) to (2u−v,u),(2u+v,u),(u+2v,v), preserving coprimality and opposite parity. Their inverses strictly decrease the largest parameter; the only admissible boundary is t=2, the (3,4,5) root. This provides a genuine one-parent/three-child certificate. It is not how a Collatz certificate works: for the shortcut map, 27 takes two odd steps and one even step, giving (9·27+5)/8=31. The +5 carry survives the two-odd/one-even count and the value grows, so the Berggren decreasing parameter cannot simply be copied across. The common geometric task is to retain the boundary coordinate that a path count forgets, not to equate the two dynamics.

## 6. What parity changes in the large-size limit

The odd regular / even near-regular bijection is measure-preserving for uniform labeled boards, because the orientation of every added arc is forced. Couple a uniform regular board on 2m+1 ports with its deletion. For any fixed t-vertex induced statistic in [0,1], sample a t-subset of the larger board and resample only when the marked port appears. The expected difference is at most t/(2m+1). Thus every fixed-size induced statistic has the same limiting behavior along the coupled odd/even families even though the exact parity seam persists.

Here is an exact residual that the leading limit erases. If d_v denotes the outdegree, every transitive triple has one source, so the cyclic triangle count is
```
C3(T)=binom(n,3)−sum_v binom(d_v,2)
     =n(n²−1)/24 − (1/2)sum_v (d_v−(n−1)/2)^2.
```
The variance term is zero on the odd regular family and n/8 on the even near-regular family. Thus the counts are n(n²−1)/24 and n(n²−4)/24, respectively, while both triangle densities tend to 1/4. This identifies both a parity-blind leading statistic and a parity-sensitive exact correction.

Finally, the proof in section 2 applies unchanged to any imbalance-one row lengths n+1 and n with n>=k−1 and k>=3, not just n=k−1. The cubic coefficient c at the linear pivot A remains exactly (k−1)(k−2)/(12k). The tail bound only used n²/(n+1)^(j−1)<=1/k^(j−3), and the correction on the lower bound decreases when A grows. Thus no positive rational consecutive progression balances in this whole range.
