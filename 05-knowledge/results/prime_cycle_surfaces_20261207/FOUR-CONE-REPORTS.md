# Why four incorrect dodecahedral reports come in opposite pairs

**PROVED using the canonical lift of spherical holonomy.** Let $T$ be any simple triangulation of the sphere on twelve vertices. If $T$ is not the icosahedron, at least four of its degrees differ from five. If exactly four differ, their deviations, in increasing order, are precisely one of
$$
             (-1,-1,1,1),\qquad (-2,-1,1,2),\qquad (-2,-2,2,2).
$$
All three occur. On the dual cubic polytope the marked height-three polar report changes by the negative of the degree deviation, so this also classifies the four wrong reports. Separating triangles require no exception. The [finite flip census](SHAPE-CLOCK.md#how-accurately-do-the-marked-readings-recognize-a-solid) gives the additional multiplicities and flip distances.

## Curvature, holonomy, and a degree-five limit

Euler gives twenty faces and total degree sixty. Put $h_i=d_i-5$ at the exceptional vertices, so $\sum h_i=0$. Metrize every face by a regular spherical icosahedral triangle of curvature one and angle $2\pi/5$. The resulting metric has area $4\pi$ and cone angle $2\pi d_i/5$ at vertex $i$. Continuing an initial chart across edges develops every triangle to an actual icosahedral face, so the orientation-preserving holonomy lies in the rotational icosahedral group. A meridian with $5\nmid d_i$ rotates about an icosahedral vertex axis and has order five.

For positively oriented standard meridians ordered as desired about the punctured sphere, their holonomies have canonical lifts $U_i\in SU(2)$ such that $\prod_iU_i=1$ and $U_i$ has eigenvalues $e^{\pm i\pi h_i/5}$. Regard $SU(2)$ as the unit quaternion sphere with its round metric. If $|h_i|\le5$, the distance from $1$ to $U_i$ is $\pi |h_i|/5$. This signed choice of lifts matters when a cone exceeds $2\pi$. [Mondello and Panov, Proposition 2.12 and Corollary 2.16](https://arxiv.org/pdf/1505.01994#page=6)

Suppose there is only one deviation of one sign, and its magnitude is at most five. Order that meridian last. The broken geodesic of successive partial products of the other lifts travels exactly the distance to the inverse of the last lift: the deviation sum is zero. Consequently the path is a minimizing great-circle arc through $1$. This also holds when the distance is $\pi$: distinct semicircles are possible, but a path of length $\pi$ between antipodes must itself be a single geodesic. A great circle through $1$ is a one-parameter subgroup of $SU(2)$. All partial products and hence all individual lifts lie in it. The projected holonomy is coaxial.

Whenever the holonomy is coaxial and at least one $d_i$ is not divisible by five, the holonomy group is $C_5$. The sphere's puncture meridians generate it, each being an identity or a fifth-order rotation about the same axis. Take the degree-five cover corresponding to the holonomy kernel, then fill its punctures. The developing map of this cover extends to an oriented branched covering of the round sphere. Locally, a cone of angle $2\pi b$ with $b$ a positive integer develops as $z\mapsto z^b$ in suitable local coordinates. Away from the filled points the development is a local isometry; compactness makes this a branched cover onto the whole sphere. Its degree is **five** since the cover has area $5\cdot4\pi$.

If $5\nmid d_i$, there is just one lift of the cone point in this kernel cover. Its total angle is $2\pi d_i$, so the local degree of development is $d_i$. Its image is one of the two axis poles, since the lifted point is fixed by the whole deck group and development is equivariant. In particular a nonintegral cone parameter with $d_i>5$ rules out coaxial holonomy. If $d_i=10$, the original angle is $4\pi$ and its meridian is the identity in $SO(3)$, although its canonical lift is $-1$. It has **five** lifts, each with angle $4\pi$ and local development degree **two**. Their images need not be poles. These are two different local calculations.

## At most three defects, and the four-defect sign split

With at most three defects, any positive excess is at most four since every negative deviation has magnitude at most two. There is only one deviation of one sign, and any positive excess gives a nonintegral parameter with $d_i>5$. The preceding two conclusions contradict one another. A single defect is already excluded by the degree sum. With no defects the spherical metric develops isometrically onto the simply connected round sphere, and its twenty faces give the icosahedron.

Now suppose there are four defects. A single short vertex cannot pay for three positive deviations. If there is a single long vertex, its excess is $3,4,5$ or $6$. The first two are excluded as above. At excess five the long vertex has degree ten and the three short vertices have degrees $3,3,4$. Holonomy is coaxial by the semicircle case. The three nonintegral low cone points each give a distinct preimage of a pole, of respective local degrees $3,3,4$. Two must lie over the same pole, demanding degree at least six in that fiber of the degree-five map. This contradiction is independent of where the five lifts of the $4\pi$ cone develop.

At excess six the long vertex has degree eleven and is adjacent to every other vertex. The three short degrees are all three. Removing the universal vertex and its open star leaves a triangulated 11-gon with no interior vertices. In this disk the remaining degrees are two and four. Properly 3-color the polygon triangulation by deleting and restoring ears. At each boundary vertex its ordered fan of neighbors alternates the two other colors. It has even length, so the preceding and following boundary neighbors have different colors. The boundary colors must therefore repeat with period three, which is impossible on an 11-cycle.

Thus there are two short and two long vertices. Balancing two deficits from $\{1,2\}$ against two positive excesses leaves the three claimed lists and one remaining candidate $(-2,-2,1,3)$.

## The icosahedral axes exclude the fourth candidate

In quaternion notation write $U_h=c_h+s_h u$ with $c_h=\cos(\pi h/5)$, $s_h=\sin(\pi h/5)$ and $u$ a signed unit vector along an icosahedral vertex axis. For two such vectors their dot product $t$ is $1,1/\sqrt5,-1/\sqrt5$ or $-1$. This follows, for example, from the normalized cyclic permutations of $(0,\pm1,\pm\phi)$, with $\phi=(1+\sqrt5)/2$. The scalar part of $U_aU_b$ is $c_ac_b-s_as_bt$.

| Paired deviations | $t=1$ | $t=1/\sqrt5$ | $t=-1/\sqrt5$ | $t=-1$ |
|---|---:|---:|---:|---:|
| $-2,-2$ | $-\phi/2$ | $-1/(2\phi)$ | $1/2$ | $1$ |
| $1,3$ | $-\phi/2$ | $-1/2$ | $0$ | $1/(2\phi)$ |

Order the meridians $-2,-2,1,3$. The products of the two pairs are inverses and must have equal scalar parts. Their only common value is $-\phi/2$, forcing the two oriented axes within each pair to coincide. Each pair product is noncentral, so it has just one axis; the inverse has that same axis. All four meridians are therefore coaxial. The degree-six and degree-eight vertices have nonintegral cone parameters and cannot occur in the degree-five development. This eliminates the last candidate.

## Four flips realize all three signatures

Label the north and south vertices $0,11$ and the two pentagonal rings $A_i=1+i$, $B_i=6+i$ for $i$ modulo five, represented by $0,\dots,4$. The faces are $(0,A_i,A_{i+1})$, $(11,B_i,B_{i+1})$, $(A_i,A_{i+1},B_i)$ and $(B_i,B_{i+1},A_{i+1})$. In the following sequence each left-hand edge has the displayed right-hand edge as the other diagonal of its two incident faces:
$$
 (0,1)\to(2,5),\quad (0,2)\to(3,5),\quad
 (1,5)\to(2,10),\quad (2,5)\to(3,10).
$$
The four-vertex signatures after steps one, two and four are the three displayed in the theorem, respectively. The lower bound and the sign restrictions came from spherical development; the four flips certify attainment directly.
