# An actual Rule 30 live-site graph is a subdivided honeycomb
2026-12-11 · Euclid

This complements the [all-tape planarity result](https://github.com/eliottcassidy2000/math/blob/8f6b8ee443f1495c26f0e0552db36f1af15ce0a2/05-knowledge/results/rule30_actual_live_wiring_planar_not_outerplanar_20261211.md). The wiring graph here keeps every permitted causal edge between two live vertices and forgets its direction for graph minors. No independent thinning is used.

Let the initial tape have ones exactly at x ≡ −1,0,1 (mod 5). For the five positions x=0,1,2,3,4 the inputs are 111,110,100,001,011, with outputs 0,0,1,1,1. Thus the output is the initial tape shifted two sites left. Translation equivariance repeats this shift at every time, and the traveling wave also defines a bi-infinite space-time solution.

In moving coordinates y=x+2t, the live points are A(k,t) at y=5k−1, B(k,t) at y=5k, and C(k,t) at y=5k+1. A forward causal edge changes y by 1,2,or 3. The complete list is
```
A(k,t) -> B(k,t+1), C(k,t+1)
B(k,t) -> C(k,t+1)
C(k,t) -> A(k+1,t+1).
```
Every B vertex has degree exactly two and subdivides a single edge. Suppressing them leaves two classes A,C, with each A(k,t) joined to C(k,t+1), C(k,t+2), C(k−1,t−1). Relabel C by shifting its time coordinate by one. The three offsets become 0,(0,1),(−1,−2); the latter two form an integer basis. This is the standard bipartite honeycomb graph with neighbor offsets 0,e₁,e₂. In particular the actual orbit realizes a regular planar two-dimensional tiling up to subdivision.

Contracting every offset-zero A–C edge gives the square lattice: the remaining edge directions are exactly the two basis vectors. Any n-by-n grid patch in the minor uses O(n) values of k and t in the original live graph; a time translation puts the whole preimage in t≥0. A finitely supported initial tape also suffices for this finite patch: copy the period-five tape on the single finite interval covering the backward cones of all vertices used in the patch, and put zeros elsewhere. The interval can have length O(n) and the time horizon can be O(n). Thus finite actual Rule 30 diagrams have arbitrarily large square-grid minors (and unbounded treewidth), even with finitely supported seeds if the seed can vary. This does not claim the same for the fixed single seed.

## A general cycle count

The live-output triples in Rule 30 are 001,010,011,100. Thus every noninitial live vertex has one live parent except at an 011 update, when it has two. In a finite complete forward cone from a single seed, each live vertex reaches that seed backwards; the graph is connected. Keeping only the leftmost live parent of each noninitial vertex produces a rooted spanning tree. Consequently the cycle rank is exactly the number of 011 births in that cone. In the planar straight-line drawing this is also the number of bounded faces, by Euler's formula. For a finite set of initial live cells, with every descendant kept through the chosen time, the same parent selection is a spanning forest with one root per initial live cell; if the full graph has s initial live cells and c components, its cycle rank is the number of 011 births minus s plus c.

## Uniqueness among single-block traveling waves

Suppose a repeating word 1^a0^b with a,b≥1 evolves in one tick to a spatial rotation of itself. For a,b≥2 the new ones are precisely the first one of the live run, the first zero following the run, and the last zero before the next run. Preservation of live number in a period forces a=3. The isolated first zero following the run can be adjacent to the other two new ones across the seam exactly when b=2. If b=1 and a≥2, just the first one of the run survives. If a=1 and b≥2, the isolated one and its two immediate neighbors become ones. The only remaining a=b=1 case is the stationary alternating tape. Therefore the only nonconstant solutions among single blocks are 10 and the honeycomb motif 11100, each up to rotation.

## Finite spatial automaton for faster traveling waves

For given p≥1 and s>p, the equation F^p(a)(x)=a(x+s) says the tape translates s sites left after p ticks. Use a spatial state of p+s consecutive bits starting at x−p. Compute the p-step center output from its first 2p+1 bits, append that output and shift the state window right by one. The appended bit is precisely the unknown at x+s. This gives a deterministic graph on 2^(p+s) states. Any bi-infinite spatial tape satisfying the traveling law gives a bi-infinite path in the graph, necessarily a directed cycle: an arbitrarily long predecessor chain in a finite functional graph can exist only at vertices on cycles. Conversely every cycle supplies such a tape. For a right shift use the reflected local rule first, then reflect the resulting spatial words.

For the honeycomb speed p=1,s=2 the eight-state transition, with state written as a binary triple, is:
```
000→000   001→011   010→101   011→111
100→001   101→010   110→100   111→110
```
The complete cycle census is by spatial words 0, 01, 00111, up to cyclic rotation. In particular no nonperiodic tape can sustain this exact fast translation law. This is phase motion of a periodic waveform; it does not exceed the causal speed of the update.

## Faithful penny packings approach the universal density ceiling

Start from [Nemenyi's three-coset realization](https://github.com/eliottcassidy2000/math/blob/537a71177dbcb7adc06bf01e9293f14f89c5de8d/05-knowledge/results/rule30_rational_penny_honeycomb_live_wave_20261211.md), but allow the two direct contacts to be asymmetric. Let e=(1,0), let u,v be unit vectors, and put U=u−2e and V=v−2e. Use centers iU+jV+qe for i,j in Z and q=0,1,2. The required displacements are, up to sign, e, U+2e and V+2e. The translation cell has three sites and four contacts.

Take u=(−1/2,√3/2), v(ε)=(−cos ε,−sin ε). At ε=0, U=(−5/2,√3/2) and V=(−3,0). Together the three cosets fill the triangular lattice of spacing one; the translation cell area is 3√3/2. A difference vector iU+jV+qe with |q|≤2 can be at unit distance only when |i|≤1. When i=0 the only unit differences are the intended e and V+2e, with signs. When i=1, the vertical coordinate is √3/2 and the horizontal coordinate must be ±1/2. Solving yields (j,q)=(0,2), (−1,0), (−1,−1); the first is intended, the other two are not. The case i=−1 follows by changing all signs. For ε>0 small, the two unwanted differences increase in length: their vertical coordinate increases by sin ε and their horizontal coordinate changes by only O(ε²). All other noncontacts stay strictly farther than one, uniformly for ε near zero: the generator matrix is uniformly invertible, so only a fixed finite set of integer triples can produce differences of length at most two. Intended contacts stay unit by construction.

Thus for ε>0 small the contact graph is faithful, and rational unit-vector approximations to u and v preserve all strict inequalities. Their disk-density tends to π/(2√3), which is the universal upper bound by [Thue's theorem](https://arxiv.org/abs/1009.4322). In site units the supremum is 2/√3. The construction only approaches it: at ε=0 the two extra contact families are present. For each rational realization the disk asymptotics are (3/|det(U,V)|)πR²+O(R) sites and (4/|det(U,V)|)πR²+O(R) contacts. Along this family those normalized densities tend to 2/√3 and 8/(3√3), respectively.

For an exact rational example take u=(−33/65,56/65), v=(−9999/10001,−200/10001). In units with common denominator 650065 the generators are U=(−1630163,560056), V=(−1950065,−13000); their integer determinant is 1113337722640. If a difference has scaled length at most 650065, the inverse generator matrix applied after subtracting qe bounds |i|,|j|<2 (use |x−650065q|≤1950195 and |y|≤650065). Exhaust the 45 combinations i,j∈{−1,0,1}, q∈{−2,…,2}. Apart from the zero triple and prescribed contacts, the least squared norm is 430730468740, exceeding 650065²=422584504225. Thus this explicit cell is faithful and has area 1113337722640/422584504225≈2.63459.

## Exact entropy up to the causal boundary of the fast tilt

Use [Weil's natural extension](https://github.com/eliottcassidy2000/math/blob/1d3f7584a8ef355d473cb320f56e60bd41535eda/05-knowledge/results/weil_rule30_fast_tilt_full_shift_and_wave_parity_20261211.md) for G=σ^(−s)F^p with s>p, where (σx)_i=x_(i+1). On histories let S act by σ on each tape and T advance one G-time. For b>0, the direction U=S^aT^b is the natural extension of H=σ^(a−sb)F^(pb). In fact the H-history indexed by k is y_k=σ^(ak)x_(bk) from a G-history (x_j). Conversely recover x_(bk) by undoing the shifts and fill the intervening G-rows by forward G steps. This is continuous both ways and intertwines U and the H-history shift. A natural extension preserves entropy: observing finitely many past coordinates over n steps adds only a bounded number of times to the corresponding base orbit observations, and projection supplies the reverse inequality.

Write L=(s+p)b−a and R=a−(s−p)b. If a≤(s−p)b, H is left-permutive on the input interval [−L,R] with R≤0. Its power H^j is left-permutive in x_(i−jL): the earliest variable has a unique sequence of extreme-input steps. Prescribe arbitrarily the successive H-row words on sites 0 through L−1. After prescribing row zero, determine the L fresh initial bits for row j by solving the output positions from L−1 down to zero. Every later input is either from a previous prescribed row's initial block or from an already-solved position; no input exceeds L−1 since R≤0. Thus an n-row strip has exactly 2^(Ln) possible words. For an arbitrary observation window of width W, n observed rows use at most W+L(n−1) initial bits, giving the matching upper bound. Consequently
`h_top(S^a T^b)=[(s+p)b−a] log 2` for b>0 and a≤(s−p)b.
In particular the boundary a=(s−p)b gives 2pb log 2 even though one local edge has zero displacement. The same finite-history count gives h_top(S^a)=|a| log 2: the outputs at finitely many earlier and later G-times over a spatial window are determined by one earliest row on that window enlarged by only a finite margin. Negative b follows by inverting U after reversing both signs. The opposite and mixed-slope entropy sectors are not determined here.

## Exact small-clearance area in the standard three-site cell

[Gauss's tilted-chain construction](https://github.com/eliottcassidy2000/math/blob/8a42593b8081aeff1757361544de51151fa32583/05-knowledge/results/gauss_rule30_penny_honeycomb_clearance_density_20261211.md) is an exact optimum in its full standard three-site presentation for all sufficiently small positive nonedge clearance η, even against a bent chain. Put x=1+η and denote by E,V,W the respective triangle areas for side lists (x,x,x), (1,x,x), and (1,1,x). The infimum is
`D(η)=4V+2W=√(4x²−1)+(x/2)√(4−x²)`
`=3√3/2+(5/√3)η−(√3/2)η²+O(η³).`

Gauss's compactness and equality argument implies that configurations competing with the upper construction converge, along subsequences as η→0, to triangular packings of spacing one, with a nondegenerate lattice and distinct three cosets. Thus for all sufficiently small η, every competing configuration has six acute Delaunay triangles per cell, continuous from such a triangular limit. The four unit contacts are Delaunay edges by the empty diameter-disk criterion, and are counted twice among the face incidences. There are no contact triangles because the contact graph is a subdivision of the honeycomb with the specific edge subdivision described above (every cycle has length at least six). If q_j counts triangles with j prescribed unit contacts, q_0+q_1+q_2=6 and q_1+2q_2=8, also counting incidences that cross the period boundary.

In a neighborhood of the unit equilateral triangle the area is strictly increasing in each side independently, since the opposite angle is acute. Replacing each noncontact side by x and keeping the contacts at one stays in that neighborhood and lower-bounds each area. Thus the total area is at least
`q₀E+q₁V+q₂W=4V+2W+q₀(E−2V+W).`
Direct expansion gives E−2V+W=(2√3/9)η²+O(η³), which is positive for sufficiently small η. Finally Gauss's construction uses b=x/2, e=1/(2x), and cell area 2b(√(1−b²)+2√(1−e²)), which equals 4V+2W exactly; the nonedge floor is x by his clearance calculation. Rational packings have the same infimum: use a slightly larger clearance and then approximate the two pairs of unit coordinates by rational points before sending the extra clearance to zero. This does not address arbitrary larger period presentations.

## Exact area optimum of the reflected straight-chain branch above the golden switch

Retain the [reflected slant presentation](https://github.com/eliottcassidy2000/math/blob/8a42593b8081aeff1757361544de51151fa32583/05-knowledge/results/gauss_rule30_penny_honeycomb_clearance_density_20261211.md) with slants (−cos α,±sin α), a straight chain of two steps (cos β,sin β), and α,β∈[0,π/2]. Let g be the required nonedge distance and φ=(1+√5)/2. For φ≤g≤√3, the minimum area within this presentation is
`sin(2θ)[3−4cos(2θ)],   θ=arcsin(g/2).`
Euler's feasible second branch attains it at α=θ, β=π−3θ.

Indeed vertical nonedges demand 2sin α≥g, or α≥θ. A specific skipped-column nonedge has squared length (cos α+cos β)²+(sin α−sin β)²=2+2cos(α+β). Thus α+β≤B=π−2θ and α≤B. For fixed α the determinant 2sin α(cos α+2cos β) is minimized by the largest allowed β, so it is bounded below by
`A(α)=sin(2α)+2sin B+2sin(2α−B).`
For θ∈[3π/10,π/3] and α∈[θ,B], both 2α and 2α−B lie strictly between 0 and π. Thus A is concave, attaining its minimum at an endpoint. Evaluation gives A(B)−A(θ)=sin(2θ)[1+2cos(2θ)]≥0, so A(θ) is the lower bound. The branch α=θ,β=B−θ is feasible: its short vertical and skipped-column gaps equal g; the adjacent-column noncontact condition reduces to 4 sin α sin β=3g²−g⁴≤1 on this interval; and the horizontal gap across two chain columns exceeds √3. For skipped columns across one slant and one chain gap the nearest gap is the one already used above, and the projection of any more distant column is longer than g. This proves equality in this presentation. Asymmetric slants, bent chains, and larger periods are not optimized by this proof.

## Reflected straight-chain optimality below the golden switch

The same reflected straight-chain presentation is exactly optimized for 1≤g≤φ, with the first (Gauss) branch attaining the infimum
`√(4g²−1)+(g/2)√(4−g²).`
At g=1, interpret the density endpoint as a limit if all nonedges must have strictly greater distance than one.

Write z=g², k=(z−1)/4, t=b²=sin²α, B=2arccos(g/2). Necessary conditions, respectively from vertical, adjacent-column, and skipped-column nonedges, are t≥z/4, e≤b−k/b, and β≤B−α. Here α,β≥0 after choosing the reflected chart, and α≤min(B,π/2). Also B−α≤π/2 because α≥arcsin(g/2). Comparing the last two bounds on e, the switch is the root
`t₊=(3+√(17−4z−4/z))/8`
of t²−(3/4)t+k²/z=0: after multiplying by b and squaring the equality is (z/2)t−k=sin B√(t(1−t)). The left side is positive on t≥z/4, and the smaller root is below z/4. Elementary squaring gives z/4≤t₊ on 1≤z≤φ²; the switch is attained before the angular endpoint. For t≤t₊ the lower area is
`D(t)=2√(t(1−t))+4√(t−(t−k)²),`
concave in t. For t≥t₊ the lower area is the angular bound A from the preceding section, concave in α because α≥B/2 at the switch (the cap e≤b forces this there). Thus only the vertical endpoint t=z/4, the switch t₊ and the far angular endpoint compete.

At the first endpoint D₀=sin B+√(4z−1). At the switch, put Q=17−4z−4/z and q=√Q. Substitution into the angular bound gives D₊=z t₊q/sin B. The inequality D₊≥D₀ is equivalent to
`√z (3q+9−2z−4/z) ≥4√((4−z)(4z−1)).`
The left parenthesis is positive. Put Y=9−2z−4/z, A=z(9Q+Y²)−16(4−z)(4z−1), C=6zY. After the first squaring we need A+Cq≥0; A≤0 and C>0 on this interval. The second square has the exact factorization
`C²Q−A²=−16(z−4)²(z−1)(z²−3z+1)(z³+44z²−8z−1)/z²≥0.`
The last cubic is positive on z≥1. This proves the switch cannot improve on D₀. For z≤2 the last angular endpoint is π/2, with area 4 sin B≥D₀, as follows from 9sin²B−(4z−1)=5z+1−9z²/4≥0. For z≥2 the endpoint is B, with area (z+2)sin B≥D₀: use sin²B≥8/9 for z≤φ²<8/3. The first branch attains D₀ at the specified clearance, by the column-distance feasibility check up to the golden switch. This establishes the two-branch answer over the full clearance range in the reflected straight presentation. The general three-site result below φ was only proved above for small η.

## Maximal-clearance area for one stretched family

Consider the honeycomb graph with edge-family lengths (r,1,1), r≥2. This is a packing result for the standard translation presentation, not an assertion that r other than two occurs as this Rule 30 wave. At required noncontact distance √3 its exact optimum area is
`√3(5/2+(r−2)√(11/12)).`
This is strictly below the all-straight area √3(r+1/2) for r≥3.

Normalize the A-to-B direct unit contacts to u=(−1/2,√3/2), v=(−1/2,−√3/2). This is forced up to a rigid motion by the degree-three angular bound: three contact neighbors at pairwise distance at least √3 must have their directions spaced by 120 degrees. Let P be the displacement along the r-link stretched chain from A to the B of the same cell. The periods are u−P,v−P, and their difference is the pure vertical period (0,√3). The same angular bound at both endpoints forces the first and last stretched links, directed from A toward B, to be (1,0).

For any interior unit link (c,s), both displacements (c,s)±(0,√3) join nonneighbors in this standard presentation. Their smaller squared length is 4−2√3|s|, so |s|≤1/(2√3), and |c|≥√(11/12). In fact c cannot change sign along the chain: the endpoint span of two successive links with opposite horizontal signs would have horizontal component at most 1−√(11/12) and vertical magnitude at most 1/√3, giving a noncontact distance less than √3. Since the first link points right, every c is positive. The determinant of the two periods has magnitude √3(P_x+1/2), proving the lower bound.

For equality, use the forced horizontal first and last link and choose each remaining link to have horizontal component √(11/12) and vertical magnitude 1/(2√3), with arbitrary signs. Modulo the vertical period, consecutive columns repeat the gaps 1,√(11/12),…,√(11/12),1,1/2. Across a chain gap the prescribed wire is unit and all its vertical translates have distance at least √3 by the preceding inequality. Across a slant gap of 1/2, the two nearest vertical offsets are ±√3/2 and give exactly the two direct contacts. Any pair skipping the slant gap plus one adjoining chain gap has horizontal offset 3/2 and nearest vertical offset √3/2, hence distance √3. All other pairs in nonadjacent columns have horizontal distance at least 2√(11/12)>√3, and within each column the spacing is √3. This proves feasibility and exactness. No larger translation cell is optimized here.

## A universal four-link motif attains the lattice area bound

In the basis (1,ω), ω=exp(iπ/3), label directions consecutively as 1,ω,ω−1,−1,−ω,1−ω. The normalized word 0012 has displacement 1+2ω, whose squared length is seven. Dilate the old lattice by this displacement, and replace each edge, directed from one old bipartition class to the other, by the rotated word. Every induced bipartite triangular-lattice graph then becomes exactly its fourfold subdivision, again realized as an induced lattice graph. A balanced honeycomb has 21 lattice points per period cell after the dilation; this is 6·4−3, so the elementary-triangle lower bound is met exactly.

The certificate checks every pair of parent edges (0,u),(v,v+w) using the six possibilities for each of u,w. Exclude configurations with a same-color unit edge or a cross-color coincident endpoint, since those are incompatible with induced bipartiteness. For every remaining configuration compare all pairs of image vertices. The only intersections are shared parent endpoints, and the only cross-chain contacts are a shared endpoint with an incident first step. Also compare each individual original vertex with the nonendpoint sites of every possible nearby chain, excluding an impossible occupied unit triangle. One path is individually induced. A forbidden pair requires |v|≤(2L+1)/√(2L−1) in ordinary Euclidean norm by the triangle inequality; in triangular coordinates its coordinate magnitudes are each at most 2|v|/√3. Hence the following finite norm check is sufficient, using only integer comparisons. This is the same universal construction framework as the longer seven-link motif, with a smaller exact-density example.

For L=4 all four individually induced words starting in direction zero and of displacement norm seven are universal: 0012, 0054, 0122, 0544. For L=5 the corresponding two words of norm nine both fail the universal pair test; this says nothing about non-universal five-link packings.

```js
const check = (L)=>{const U=[[1,0],[0,1],[-1,1],[-1,0],[0,-1],[1,-1]],norm=([a,b])=>a*a+a*b+b*b,add=([a,b],[c,d])=>[a+c,b+d],sub=([a,b],[c,d])=>[a-c,b-d],mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c+b*d],dir=(i)=>U[i%6];let total=0,valid=[];
function verify(P){const w=P.at(-1),T=norm(w),bound=Math.ceil(2*(2*L+1)/Math.sqrt(3*T));const paths=U.map(u=>P.map(p=>mul(u,p)));
 for(let a=0;a<6;a++)for(let b=0;b<6;b++)for(let i=-bound;i<=bound;i++)for(let j=-bound;j<=bound;j++){
 const v=[i,j],u=U[a],z=add(v,U[b]);if(norm(v)===0&&norm(sub(z,u))===0)continue;
 if(norm(v)===1||norm(sub(z,u))===1||norm(z)===0||norm(sub(v,u))===0)continue;
 const t=mul(w,v),same0=norm(v)===0,same1=norm(sub(z,u))===0;
 for(let i=0;i<=L;i++)for(let j=0;j<=L;j++){const d=norm(sub(paths[a][i],add(t,paths[b][j])));
 if(d===0){if(!(same0&&i===0&&j===0||same1&&i===L&&j===L))return false;}
 if(d===1){if(!(same0&&(i===0&&j===1||i===1&&j===0)||same1&&(i===L&&j===L-1||i===L-1&&j===L)))return false;}
 }}
 for(const u of U)for(let i=-bound;i<=bound;i++)for(let j=-bound;j<=bound;j++){
 const v=[i,j];if(norm(v)===0||norm(sub(v,u))===0)continue;
 if(norm(v)===1&&norm(sub(v,u))===1)continue;
 const t=mul(w,v);
 for(let h=1;h<L;h++)if(norm(sub(t,mul(u,P[h])))<=1)return false;
 }
 return true;}
function dfs(w,P){if(w.length===L){if(norm(P.at(-1))!==2*L-1)return;total++;if(verify(P))valid.push({w,net:P.at(-1)});return;}
for(let d=0;d<6;d++){let x=add(P.at(-1),dir(d));if(P.slice(0,-1).some(y=>norm(sub(x,y))<=1))continue;dfs(w+d,[...P,x]);}}
dfs("0",[[0,0],U[0]]);return {L,total,valid};}
console.log(check(4));
console.log(check(5));
```

## Integral cycle arithmetic after the torus double switch

In the marked symmetric double-switch situation, a subdivided K₃,₃ appears with row lengths a,b,c. Each edge incident to left vertex i has the same subdivision length, respectively a,b,c. Let D=ab+ac+bc and d=gcd(a,b,c). The critical group of the finite undirected graph is
`Z/d ⊕ Z/(3d) ⊕ Z/(D/d) ⊕ Z/(3D/d),`
with the convention that Z/1 is trivial. These direct factors are not claimed to be ordered invariant factors. In particular the spanning-tree count is 9D². For row lengths (3,1,4) and (4,1,7), the counts are 3249 and 13689, respectively.

Every integer flow on the subdivision is constant along each edge chain, so it is a 3-by-3 integer matrix with zero row and column sums. Its upper left 2-by-2 entries are free, giving an integral basis (e_i−e₃)⊗(e_j−e₃). Its physical squared norm weights the three left rows by a,b,c; hence the Gram matrix is U⊗V with U=[[a+c,c],[c,b+c]] and V=[[2,1],[1,2]]. Smith reduction of U gives d,D/d, and for V gives 1,3. Tensoring the unimodular transformations is still unimodular. The [integral-flow lattice theorem](https://www.numdam.org/item/BSMF_1997__125_2_167_0/) identifies its discriminant group with the graph critical group, whose cardinality is the number of spanning trees. The original theta quotient with three path lengths r,s,t has just the U factor with those lengths substituted.

The same proof handles any complete bipartite template with row-controlled lengths. For K_{m,n}, let the left row lengths be a_1,…,a_m, and set U=diag(a_1,…,a_(m−1))+a_m J, V=I_(n−1)+J. The Gram is U⊗V; if U has Smith entries s_i, the critical group has n−2 copies of each Z/s_i and one Z/(n s_i). For 1≤j≤m−2 the jth determinantal divisor of U is the gcd of all products of j different a_i. An off-principal nonzero minor with j−1 common indices gives a_m times the product on the intersection (up to sign); each such product occurs because two distinct indices remain. Principal minors are the product of those j diagonal lengths plus a_m times the sum of products omitting one. Subtracting the off-principal minors generates the products not containing a_m. The final divisor is det U=Σ_i ∏_(l≠i) a_l. This calculation is for undirected flow arithmetic, not a Hamiltonian-path count.
