# Regular-tournament tight frame: exact all-order minimum fourth moment

**PROVED.** For odd n≥5, normalize each named regular tournament sign vector by sqrt(N), N=binom(n,2). On its cycle-space sphere of dimension D−1, D=N−n+1=(n−1)(n−2)/2, the directional fourth moment has minimum 1/D². Its minimizers are **precisely the 2N signed normalized projections of physical edge-coordinate vectors onto the cycle space**. This strengthens the [all-order regular-frame covariance](https://github.com/eliottcassidy2000/each-problem/commit/cd04ffc7372d640a58327f9a09261bbe26c1dd27) into a classification of an extremum, and excludes a spherical 4-design at every odd order n≥5. For n=3 the cycle space is one-dimensional and both directions trivially minimize.

Let B be an oriented incidence matrix of K_n and P=I−B^T B/n its cycle projector. The uniform regular orientation frame X=x/sqrt(N) has E XX^T=P/D by the cited identity. For unit u in the cycle space, put F(u)=E〈u,X〉^4. Jensen gives F(u)≥(E〈u,X〉²)^2=1/D², equality iff |〈u,X〉|=1/sqrt(D) at every regular tournament. At u=P e/||P e||, 〈u,x〉=x_e/||P e|| with x_e=±1, so equality holds.

## Uniqueness: the integral circulation polytope rules out hidden directions

Let K={x∈[-1,1]^N: Bx=0}. The vertices of K are exactly the regular orientation vectors. To see this put y=(x+1)/2, so By=B1/2 with integral RHS because each degree n−1 is even. At a putative vertex with a fractional edge, the fractional-edge graph cannot have a leaf: the associated integral incidence equation at that leaf would force that edge integral. A nonempty finite fractional graph with minimum degree at least two contains a cycle. Perturbing its fractional coordinates along the corresponding signed cycle by sufficiently small ±ε preserves flow balance and all bounds, contradicting extremality. Hence every vertex is binary; conversely a binary corner cannot be a nontrivial convex combination of other cube points. K is full-dimensional relative to ker B, since it contains a neighborhood of zero in that subspace.

Suppose F(u)=1/D². All K vertices lie on the two supporting parallel hyperplanes 〈u,x〉=±sqrt(N/D). Each is a proper face of K. The average of the vertices at the positive face has some saturated cube coordinate x_e=σ (otherwise it would be relative-interior to K); consequently every vertex on that face has x_e=σ. Likewise every vertex on the opposite face has x_f=τ for some edge f and sign τ.

If e≠f then prescribe x_e=−σ and x_f=−τ. These two distinct edge orientations can always be extended to a regular tournament on odd n≥5. Indeed take a fixed cyclic regular tournament and relabel. For disjoint edges choose any four distinct images and order each pair independently to realize its desired sign. For edges sharing one vertex, choose an image of the common vertex and two appropriate incoming/outgoing neighbors; it has (n−1)/2≥2 neighbors on each side. This produces a regular vertex missing both supposed faces, a contradiction. Hence e=f. The two signs must be opposite because the union of the faces covers all vertices and the single edge has both orientations (or use global converse). It follows that 〈u,x〉 equals σ sqrt(N/D) x_e at **every** regular vertex. Since K has full span ker B, u=σ sqrt(N/D) P e. As ||P e||²=1−2/n=D/N, this is exactly a normalized edge projection. They are distinct up to sign for distinct physical edges, by the same two-edge extension argument. This completes the classification.

The sphere fourth moment is 3/[D(D+2)], strictly above the attained minimum for D>1; the exact discrepancy is 2(D−1)/[D²(D+2)]. In particular the n=5 frame has 20 minimum directions in its six-dimensional span; these are not the 24 orientation points themselves.

## All-order named triangle direction

For a signed directed triangle cycle vector c normalized by sqrt3, its inner product with x is ±1 or ±3, the latter precisely when the triangle is cyclic. Every regular tournament has exactly
```
binom(n,3) − n binom((n−1)/2,2) = n(n²−1)/24
```
directed triangles: each transitive triple has one source, counted by pairs of its outneighbors. Thus a fixed named triangle is cyclic with probability (n+1)/(4(n−2)). Consequently the normalized directional fourth moment equals
```
[1+80·(n+1)/(4(n−2))]/(9N²) = (7n+6)/(3(n−2)N²).
```
At n=5 this is 41/900; compared with the spherical moment the ratio tends to 7/9 as n grows. This named triangle direction is distinct from the absolute edge-projection minimum.

## Exact replay and archival links

All lexicographic edge masks at n=3,5,7: regular board counts 2,24,2640; named triangle cyclic counts 2,12,1056. These verify the exact triangle law at the first three sizes. The following integer enumeration suffices:
```js
for(let n of [3,5,7]){
 let E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 let a=E.findIndex(e=>e[0]===0&&e[1]===1),b=E.findIndex(e=>e[0]===1&&e[1]===2),c=E.findIndex(e=>e[0]===0&&e[1]===2);
 let R=0,C=0;
 for(let M=0;M<2**E.length;M++){
  let d=new Uint8Array(n);for(let e=0;e<E.length;e++){let [i,j]=E[e];d[(M>>e)&1?i:j]++}
  if(!d.every(v=>v===(n-1)/2))continue;R++;
  let s=2*((M>>a)&1)-1+2*((M>>b)&1)-1-(2*((M>>c)&1)-1);if(Math.abs(s)===3)C++;
 }
 console.log(n,R,C);
}
```
- [Ordinary score-lattice forest polynomial](https://github.com/eliottcassidy2000/each-problem/commit/11050071273a0b108c7a87a69e63edbb62694d47) retains the literal incidence integrality. Here cube-facet coverage, not just covariance rank, certifies uniqueness of minimum fourth-moment directions.
- [Regular five crown](https://github.com/eliottcassidy2000/each-problem/commit/6e0dddee97fc96d6892113fee0dc86bf6da37ad3) concerns antipodal quotient adjacency; edge projections in the dual direction sphere are a different object.
- [Named score erasure signed cactus](https://github.com/eliottcassidy2000/math/commit/4a490d1eb14a2bef1d571e09452600fbedff78b4) also uses exact binary feasibility rather than identifying the integer carrier with its Euclidean span. No statement about all quartic stationary directions or maximum fourth moment is made.

## A second exact five-site slice: the frame points are not quartic stationary

The fivefold rotational stabilizer of the cyclic regular tournament on Z/5 fixes the plane spanned by unit signed cycle directions c₁,c₂ for the step-1 and step-2 pentagons. Their supports are disjoint, so they are orthonormal. They span the entire rotationally invariant cycle space (the rotation has two arc orbits, and each directed pentagon is a circulation). For direction u=a c₁+b c₂, a²+b²=1, the exact fourth-moment profile is
```
F(u)=83/1500·(a⁴+b⁴)+2/125·(a³b−ab³)+67/250·a²b²
    =3/40 − (59/3000)cos(4θ) + (1/250)sin(4θ), a=cos θ, b=sin θ.
```
This follows from the exact 24-board table of signed pentagon sums (S₁,S₂): (±5,±5), each of four choices once; and (−3,−1),(1,−3),(−1,3),(3,1), each five times. The normalized inner product is (a S₁+b S₂)/sqrt(50). The table is a finite integer claim reproduced by the mask loop above with S₁=Σ_{i→i+1}x_e and S₂=Σ_{i→i+2}x_e (indices mod5, oriented signs). In particular the exact fourth moment extrema *on this plane's unit circle* are (45±sqrt145)/600, approximately 0.0549306757 and 0.0950693243. The higher value is also a rigorous lower bound for the full-sphere maximum, not a global upper bound.

At the cyclic regular frame point θ=π/4 the fourth moment is 71/750≈0.0946666667, but its derivative along this circle is −2/125≠0. Since all 24 frame points are relabelings of that board (the five-site regular unlabeled tournament is unique), **none is even a stationary direction of the full-sphere fourth-moment functional**. This is a sharper distinction from assuming point directions maximize their own fourth moment; no global maximum classification is claimed.

## Six equi-isoclinic planes, signed holonomy and a sharper global upper bound

Pair the twelve antipodal frame lines into their six orthogonal-mate planes L_i. Each plane is the two-dimensional fixed subspace for one C₅ subgroup; on Z/5 its four orientation points are the four choices of signs of the two directed pentagons. The six distinct order-five subgroups give all 24 orientations once: the cyclic board's automorphism group has order five since the vertex stabilizer embeds into S₂×S₂ (permutations within its two in- and two out-neighbors) and tournament automorphism groups have odd order. Relabeling the cyclic board gives 24, already the exact total. Its stabilizing C₅ is unique.

On any other plane, the normalized transition matrix in orthonormal frame-pair bases has entries ±1/5 and ±2/5, with orthogonal rows of squared norm 1/5 (exact finite pair table below). Therefore if P_i projects onto L_i, then P_i P_j P_i=(1/5)P_i for i≠j; also ΣP_i=2I by the regular frame identity. This is a tight equi-isoclinic fusion frame of six real 2-planes in six dimensions.

The determinant sign of the transition map L_j→L_i changes by the product of the two orientation gauge switches, so its triangle product is intrinsic. All twenty triangle products are −1 in the exact table. In particular no orthogonal complex structure on the ambient six-dimensional space can preserve every L_i: if one existed, each orthogonal projection would commute with it, and each nonzero transition map between invariant real 2-planes would be complex linear and orientation-preserving in their induced complex orientations. The negative triangle product forbids this. This gives a literal signed return obstruction, despite the uniform metric pair angle.

A useful Euclidean upper bound: identify the cycle space of K₅ with Λ²W for W the four-dimensional sum-zero hyperplane of R⁵. Contraction with the all-ones unit gives precisely the incidence map, so ker B is Λ²W. Its Hodge star has ± eigenspaces of dimension three and commutes with every even permutation. Each L_i is star-invariant and splits into one line in each eigenspace: the order-five action on W is a direct sum of two real rotation planes of unequal nontrivial characters, so its fixed exterior-square space is their two area lines and star interchanges them. Each eigenspace consequently contains six unit lines a_i or b_i with squared off-diagonal inner products 1/5 by the isoclinic transition calculation above. In three dimensions their rank-one projectors have Gram diagonal 1 and off-diagonal 1/5, hence span Sym²(R³). Their sum is 2I (apply the Gram to this sum and compare with 2I), and the traceless-centered Gram has eigenvalue 4/5 on the five-dimensional space. It follows directly that for all v in either eigenspace, Σ_i (a_i·v)^4=6||v||⁴/5, and likewise for b.

For unit u=v+w in the two Hodge eigenspaces set q_i=||P_i u||²=(a_i·v)²+(b_i·w)². Cauchy gives Σ q_i²≤(6/5)(||v||²+||w||²)²=6/5, with equality attained, for example, at a vector in just one eigenspace. In the orthonormal frame-pair basis of plane i, the sum of the two fourth powers of inner products is at most q_i². Averaging over the twelve antipodal lines gives the rigorous **global bound F(u)≤1/10**, improving the bound 19/180 from the rank-one tensor operator alone. Together with the exact plane maximum, the full-sphere maximum lies in [(45+sqrt145)/600,1/10]. This does not assert the lower endpoint is optimal.

### Tiny exact signed-plane replay

In the first-half-edge-positive list of 12 regular sign vectors in increasing mask order, pair zero-dot vectors (0,3),(1,9),(2,5),(4,10),(6,7),(8,11). In lexicographic pair-of-planes order, determinant signs of the raw 2x2 transition Gram matrices (dot products divided by 10) are −,+,+,−,+,+,+,−,+,−,+,−,+,−,+. Each matrix times its transpose equals I/5. The twenty triangle products are −1. This is reproducible by selecting the regular vectors in the mask replay above whose first sign is +, pairing the unique zero-dot mate, and taking the two-by-two matrices of dot products. The orientation obstruction is independent of these arbitrary pair gauges.

## Global maximum closes: exactly 24 maximizing directions, four per mate plane

**PROVED** (sharpens the bounds above). The full six-dimensional unit sphere has fourth-moment maximum (45+sqrt145)/600, attained precisely at the four circle maxima in each of the six orthogonal-mate planes. Thus there are exactly 24 maximizing directions, not the original 24 frame directions.

### The complementary three-dimensional coordinate banks

Choose the Hodge eigenline gauges consistently by transporting an orthonormal pair a_i,b_i from one plane via A₅, with a_i in the + sector and b_i in the − sector. The plane stabilizer in A₅ is D₅ (the normalizer of its unique C₅); a generator of the involutory complement reverses the cyclic generator and acts by −I on the two directed pentagon circulation directions, so the choices differ only by a simultaneous sign. The action of A₅ on the six planes is two-transitive: the C₅ in a stabilizer acts transitively on the other five subgroups because it cannot normalize any other C₅ (the latter normalizer has a unique Sylow 5-subgroup). Thus signs of transition determinants in these simultaneous gauges are constant by transitivity and the orientation-preserving action on the two-line plane gauges. Their intrinsic triangle products are all negative by the verified table, so the constant determinant sign must be negative. Consequently the two six-line Gram matrices G_a,G_b satisfy G_a+G_b=2I (unit diagonals, opposite off-diagonal signs at absolute value 1/sqrt5). They each have rank three and nonzero eigenvalues 2 by the frame identity; hence G_aG_b=0 and their image coordinate subspaces in R⁶ are orthogonal. In particular, for u=v+w in the Hodge decomposition, x_i=a_i·v, y_i=b_i·w satisfy Σ_i x_i y_i=0.

In those same gauges each orthonormal mate pair of frame vectors has coordinates (α,β),(−β,α) with constant α,β, signs of the frame vectors being irrelevant. α²+β²=1 and α²β²=1/5. For an explicit check in the ordered step-1 and step-2 normalized pentagon direction basis, star has matrix (1/sqrt5)[[2,−1],[−1,−2]], obtained by the exterior-star formula on the sum-zero hyperplane (wedge with the all-ones unit vector then use the ambient star in R⁵). Thus the equal combination of the pentagon directions has star expectation −1/sqrt5, giving its squared Hodge coordinates (1∓1/sqrt5)/2. In particular α⁴+β⁴=3/5 and |4αβ(α²−β²)|=4/5. The gauges transported by A₅ give a single constant cross-term sign in all six planes.

### Exact quartic inequality

Let p=||v||², q=||w||², p+q=1, t=(p−q)². The preceding three-dimensional design identities give
```
Σx_i²=2p, Σy_i²=2q,
A=Σ(x_i⁴+y_i⁴)=6/5(p²+q²)=3/5(1+t).
C=Σx_i²y_i² ≤ 6pq/5 =3/10(1−t).
```
Expanding the two orthonormal frame coordinates per plane gives 12F=(3/5)A+(12/5)C ±(4/5)D, D=Σ x_i y_i(x_i²−y_i²). Since Σ x_i y_i=0, subtract the average (p−q)/3 from the second factor before Cauchy:
```
|D| ≤ sqrt[C(A−2C−(2/3)t)] = sqrt[C(3/5−t/15−2C)].
F ≤ [ (9/25)(1+t) + (12/5)C + (4/5)sqrt(C(3/5−t/15−2C)) ]/12.
```
This uses the actual signed complementary subspaces; omitting their orthogonality would give a weaker bound.

For fixed t, write K=3/5−t/15. The C-dependent concave function g(C)=(12/5)C+(4/5)sqrt(C(K−2C)) has unconstrained maximum (K/5)(3+sqrt11) at C*=(K/4)(1+3/sqrt11). Under the constraint C≤(3/10)(1−t), its maximum is at min(C*,(3/10)(1−t)). The crossing t₀=9(2−s)/(18−s), s=1+3/sqrt11, lies between 0 and 1/16. In 0≤t≤t₀ the resulting bound on F is linear increasing (coefficient [9/25−(3+sqrt11)/75]/12>0). For t≥t₀ the bound becomes
```
F ≤ (27−9t+8 sqrt(t(1−t)))/300.
```
On [0,1] this has its unique maximum (45+sqrt145)/600 at t*=(1−9/sqrt145)/2>1/8>t₀, by writing z=2t−1 and maximizing the linear form −(9/2)z+4sqrt(1−z²). Thus the earlier plane lower bound is the full-sphere exact maximum.

### Equality classification

A global maximum forces t=t*, C=Cmax and equality in both Cauchy inequalities. Since p,q>0, equality in the first gives x_i²/p=y_i²/q=s_i². Equality in the centered inequality gives x_i y_i proportional to x_i²−y_i²−(p−q)/3. Since t*>0 and the cross term doesn't vanish, no s_i is zero. Write y_i/sqrt q=ε_i x_i/sqrt p with ε_i=±1. The equality relation makes s_i² constant within each of the two sign groups. Both groups are nonempty as Σ x_i y_i=0; in fact their sums of s_i² are each 1 (total sum 2). If the positive group has k elements, then Σs_i⁴=1/k+1/(6−k)=6/5 by the projective design, forcing k(6−k)=5 and k=1 or5. Hence one distinguished i has s_i²=1, and all the others have s_i²=1/5. This forces v parallel to a_i and w parallel to b_i by unit-direction Cauchy equality, i.e. u lies in L_i. Each distinct plane has exactly four maximum unit vectors by its nonconstant circle quartic profile, and two such planes meet only at 0 by their isoclinic angle <1. This proves precisely 24 global maxima, with no further solutions. In the opposite direction the plane profile supplies equality, including the required constant cross-term sign at its circle maxima.

The 24 maxima, 24 original regular tournament vectors, and 20 minimum coordinate directions are three distinct sets in the same six-dimensional cycle-space carrier. None needs identification with the four-dimensional 24-cell.
