# Twenty-seven sites: a planar unit-distance drawing, a three-dimensional walk, and a ternary Moore readout

**PROVED:** an induced unit-distance realization of the cubic
lattice in the Euclidean plane; a Pythagorean family with the same
finite patches and a quantitative two-to-three rank crossover;
a marked \(K_5\) transport for the Berggren words with an exact
mixing spectrum; and a Collatz cylinder on which the first three
odds can be followed by any prescribed number of divisions.
**FINITE-EXACT:** the two 27-site adjacency tests and all 27
three-letter Berggren/transport paths. No resolution of the
planar Jacobian, general Collatz, or the plane chromatic problem
is claimed.

Inherit the [marked Paley–Moore reading](paley_3_27_moore_edge_grid_platonic_trade_lattice_20261209.md),
[degree-two to degree-three rooted simplex ranks](rooted_moore_simplex_berggren_zsigmondy_27_20261208.md),
[27-word Berggren closure](berggren_27_catalan_petersen_closure_20261208/README.md),
[exact unit-metric compatibility](rank_geometry_metagraph_20261026/unit_distance/RESULT.md),
[nonproperness plumbing](planar_jc48_sep06_boundary_plumbing.md),
and [finite Collatz receipt compiler](collatz_bulk_descent_receipts_square_spine_height_code_20261209.md).
The new common feature is a **projection that preserves a
specified finite test while changing the global return problem**.
The retained carrier is different for graph coloring, random
walks, the Keller map and Collatz; identifying them would discard
exactly the information we need.

## 1. The 27-point experiment is genuinely planar in metric, and nonplanar as a graph

For integers \(m,n,k\) place the lattice site at
\[
 f(m,n,k)=(m,n)+k(1/\sqrt2,1/\sqrt2).
\]
This is injective. Its squared length is
\[
 \|f(m,n,k)\|^2=m^2+n^2+k^2+\sqrt2\,k(m+n).
\]
Equality to one requires the irrational coefficient to vanish
and \(m^2+n^2+k^2=1\). Thus the unit-distance graph **induced**
on these planar points is exactly the cubic lattice
\(\mathbb Z^3\) with its six unit steps. Its \(3^3\)-point
box \(\{0,1,2\}^3\) has 54 edges. It is bipartite, so a
planar embedding would require \(54\le2\cdot27-4=50\).
The \(2^3\)-point cubic box is the ordinary planar cube.
This is a literal first nonplanar box of the cubic sequence,
embedded by straight unit-length edges in the plane **with
crossings**. Its chromatic number is exactly two, not six.
The distinction between planar drawing coordinates and
topologically planar graph is essential to Hadwiger–Nelson.

Compare a primitive Pythagorean triple \(a^2+b^2=c^2\),
and replace the third unit vector by \((a/c,b/c)\).
The projection
\[
 f_c(m,n,k)=(m,n)+k(a/c,b/c)
\]
has kernel precisely \(\mathbb Z(a,b,-c)\), using
\(\gcd(a,c)=\gcd(b,c)=1\). The named six-step graph is
\(\mathbb Z^3/\mathbb Z(a,b,-c)\), a rank-two lattice
graph. The **entire** ambient unit-distance graph on its
image is bipartite: in the common denominator \(c\), color
by numerator-coordinate sum modulo two. A square sum
equal to \(c^2\) has odd coordinate sum because \(c\) is
odd. But the ambient graph can include additional unit
directions, and the random walk below uses only the six
named steps.

**Uniform induced patch theorem.** Suppose a difference
\((m,n,k)\), each coordinate bounded by \(R\), gives a unit
edge and is not one of the six standard differences. Then
\(k\ne0\) and \((m,n)\ne(0,0)\). The squared norm equation
implies
\[
 c(m^2+n^2+k^2-1)+2k(am+bn)=0 .
\]
Hence \(c/\gcd(c,k)\mid am+bn\). Modulo the same divisor,
\(a^2+b^2=0\) and both coefficients are units. Squaring
and eliminating one coefficient yields
\(c/\gcd(c,k)\mid m^2+n^2\).
In particular \(c\le |k|(m^2+n^2)\le2R^3\).
Therefore if \(c>2R^3\), there are no extra unit edges
on any coordinate box of differences \(\le R\); labels in
the box are distinct by the kernel formula. For prime
\(c\) the stronger sufficient condition \(2R^2<c\) works,
since then every relevant \(k\ne0\) is a unit modulo \(c\).
In particular the primitive \((20,21,29)\) gives a
**rational** induced realization of the same 27-point box.
Both the rational and irrational examples thus give
genuinely planar unit-metric 27-point tests with identical
full unit adjacency and opposite large-scale walk behavior.

The first short relation in the named rational walk has
length \(L=a+b+c\), always even. For \(2R+1<L\), the
rooted radius-\(R\) named-step ball has no wrap or extra
named adjacency. At \(L\) steps, the first two extra
returns have lifted endpoints \(\pm(a,b,-c)\). Their
extra probability is exactly
\(2\,L!/(a!b!c!)\,6^{-L}\).


**All rational Berggren directions still have one common
two-coloring.** This obstruction is not confined to one
hypotenuse. Let \(R=\mathbb Z_{(2)}\), the rationals with odd
reduced denominator. Every rational unit vector lies in
\(R^2\): after clearing denominators minimally, an even
hypotenuse would force both numerators to be even modulo
four. In fact the reduction of its coordinate sum modulo two
is always one. Thus even allowing every rational unit vector
from the entire Berggren tree and every rational translation,
unit edges stay within cosets of \(R^2\) in \(\mathbb Q^2\).
Choose one origin for each coset and reduce the relative
coordinate sum modulo two. This gives a genuine two-coloring
of the full rational-plane unit-distance graph. The same
ternary address system can generate a nonplanar box and a
microscopic three-dimensional walk while being incapable
of creating even an odd unit-distance cycle in those
rational coordinates. To attack the coloring problem through
these carriers one must add a nonrational constraint, not
just run the rational tree longer.

## 2. Drunk men and drunk birds: the crossover is at \(c^2\)

Let \(S_t\) be simple symmetric random walk on \(\mathbb Z^3\).
Name all steps uniformly as above; in the irrational case
the return probability is \(p_t^{(3)}(0)\). In the rational
case, the return probability is exactly the wrapped kernel
\[
 p_t^{(c)}(0)=\sum_{j\in\mathbb Z}p_t^{(3)}(j(a,b,-c)).
\]
For all even \(t\ge2\), with absolute constants independent
of the primitive triple,
\[
 \boxed{\quad p_t^{(c)}(0)\asymp
 t^{-3/2}\left(1+\frac{\sqrt t}{c}\right).\quad}           \tag{1}
\]
All odd-time returns vanish by parity. Thus the same finite
walk initially looks three-dimensional; on time scales
well past \(c^2\), its return probability behaves as
\(1/(c t)\). It is recurrent for every rational triple,
and transient for the irrational graph, even though all
these graphs can be drawn using unit segments in the plane.

There is a sharp, leg-independent crossover profile.
If \(c\to\infty\), \(t\) is even and \(t/c^2\to\lambda>0\), then
\[
 \frac{p_t^{(c)}(0)}{p_t^{(3)}(0)}
       \longrightarrow\sum_{j\in\mathbb Z}e^{-3j^2/\lambda}.
                                                               \tag{2}
\]
For each fixed rational triple,
\(p_t^{(c)}(0)\sim 3/(\pi\sqrt2\,c\,t)\) along even \(t\).

**Proof of the estimates.** The Fourier multiplier of the
lift is \(\phi(\theta)=(\cos\theta_1+\cos\theta_2+\cos\theta_3)/3\).
On the Fourier torus, its absolute value reaches one only
at zero and at \((\pi,\pi,\pi)\). Quadratic expansion
and integration give \(\sup_x p_t^{(3)}(x)\ll t^{-3/2}\).
Splitting a walk into two almost equal halves, at least
one must have displacement \(\ge\|x\|/2\) for total \(x\).
Bound the other by the uniform kernel supremum and use
the usual exponential bound for sums of bounded symmetric
increments (coordinatewise Chernoff). This yields
\(p_t^{(3)}(x)\ll t^{-3/2}\exp(-c_0\|x\|^2/t)\)
for an absolute \(c_0>0\).
Near the two Fourier maxima, substitute \(\theta=\xi/\sqrt t\)
after translating the center. Gaussian dominated convergence
gives, uniformly for \(\|x\|/\sqrt t\) in a bounded range
and compatible parity,
\[
 p_t^{(3)}(x)
 =2\left(\frac3{2\pi t}\right)^{3/2}
       e^{-3\|x\|^2/(2t)}+o(t^{-3/2}).
\]
The two equal terms occur because \(t\) and the coordinate
sum of \(x\) have the same parity. Uniformity follows because
the error in the rescaled Fourier integrand is bounded in
\(L^1\) independent of its oscillatory phase. Use
\(\|(a,b,-c)\|=\sqrt2\,c\). An upper Gaussian sum and the
lower count of \(j\)'s in \(\|j(a,b,-c)\|\le\sqrt t\)
prove (1). The same domination gives (2) by termwise
limits, and gives the stated fixed-\(c\) asymptotic by a
Riemann sum (truncate at a fixed multiple of \(\sqrt t\)
and use the exponential tails). Return-kernel summability
is equivalent to transience by the first-return renewal
identity; divergence gives recurrence. Thus the conclusion
does not depend on observing an arbitrary sample trajectory.

**The tilings read this correctly.** Square and triangular
unit tilings themselves carry symmetric finite-range walks
on rank-two groups and are recurrent by the same quadratic
Fourier argument. The two-step hexagonal walk on one
bipartite class is a lazy triangular walk, also recurrent.
The five finite Platonic skeletons are recurrent merely
because they are finite, despite being realized in 3D.
An infinite square grid even has the same abstract
4-regular universal covering tree as \(K_5\), whose simple
walk has three outward choices and one inward choice away
from its root and is transient. Neither three forward
choices nor a Euclidean embedding dimension decides return.
The angular \(3\to5\) classification concerns regular
faces and vertex figures, not this rank transition.

## 3. Two exact finite projections: the 27-site Paley box and the five-label Moore box

Reduction modulo three of all three lattice coordinates gives
\((\mathbb Z/3)^3\). Its periodic named-step graph is the
Cartesian product of three triangles. Choose a field basis of
\(\mathbb F_{27}/\mathbb F_3\): these three coordinate
directions at the 27 labels are three **actual** line
families of Paley 27 (each coordinate line is the directed
triangle, up to choosing its sign). The finite projection
adds the wrap edges, turning each of the three-site
coordinate paths into a triangle. Its undirected count
is 81 edges instead of the unwrapped box's 54. The
other ten Paley directions are not part of this walk.
The adjacency spectrum of the Cartesian product is
\(6,3,0,-3\) with multiplicities \(1,6,12,8\), by adding
the three triangle eigenvalues \(2,-1,-1\).
Its uniform walk mixes with nontrivial modulus \(1/2\);
both planar realizations above can have this identical
abstract finite Markov projection from the lifted
\(\mathbb Z^3\) **named-step history**. It is in general
not a quotient of the rational rank-two graph: the mod-3
projection would need to kill its relation vector, which
it does not for a primitive triple. The finite projection
keeps a clock of the path, not just its rational endpoint.

For a separate exact use of \(3^3\), take five labels of
\(K_5\) and initialize the ordered edge \(0\to1\). Every
nonbacktracking extension has exactly three choices, so
its word tree is the same full ternary tree that indexes
the primitive Pythagorean triples in the Berggren
construction. The underlying covering graph is
4-regular, not the cubic Petersen graph. For a concrete
tournament-aware assignment, orient the five labels by
the regular cyclic tournament with differences \(1,2\).
Starting from an ordered pair, sort the three remaining
sites by their two comparison bits against that pair;
break a two-way tie by their mutual comparison. A
three-way tie is impossible by regularity. This is
an intrinsic ternary slot order on the **marked pair**
and is equivariant under relabelling the tournament.
Following only forward tournament arcs instead would
leave two, not three, choices after every directed edge.

At depth 3 the 27 words carry 27 distinct primitive
Berggren triples and have 16 distinct ordered final
edges. The new end-vertex marginals on
\(0,1,2,3,4\) are \(6,9,4,4,4\). Forgetting final-edge
orientation uses all ten unordered pairs: weight 3 on
\(\{0,1\}\), 4 on each other edge through 0, and 2 on
each of the six remaining pairs. Of the 27 walks,
only \(2^3=8\) follow directed tournament comparisons
throughout. This gives 27 actual slots, not 27 distinct
endpoint states. The same ten unordered pair labels
are the vertices of Petersen when disjointness defines
adjacency. Consecutive edges in our walk instead
**intersect**. Therefore the projection runs on
\(L(K_5)=\overline{\mathrm{Petersen}}\), with a marked
nonbacktracking condition, not directly on Petersen.
Taking the complement on those ten states is the exact
operation that relates the two geometries.

**A finite fixed point and its exact contraction.**
On functions of the 20 ordered edges write
\((Bf)(u,v)=\sum_{w\ne u,v}f(v,w)\).
The uniform distribution is fixed by \(B/3\), also an
instance of Brouwer on the probability simplex. In
fact its spectrum is \(1\), \(+1/3\) six times,
\(-1/3\) five times, and
\((-1\pm i\sqrt{11})/6\) four times each.
To see this without a determinant identity, separate
constants and functions \(a(u)+b(v)\) with zero-sum
\(a,b\). The latter act by
\((a,b)\mapsto(-b,3a-b)\), giving \(x^2+x+3\) before
normalizing. On the remaining functions with both
row and column sums zero, \(Bf(u,v)=-f(v,u)\).
The symmetric subspace there has dimension \(10-5=5\)
(unsigned row-sum rank five on a complete nonbipartite
graph), and the antisymmetric subspace has dimension
\(10-4=6\). All eigenvalues in the nonconstant sector
have modulus at most \(1/\sqrt3\), so the finite
ordered-edge mixing has a uniform exponential bound.
Yet the ternary covering paths move outward one level
at every nonbacktracking step. The fixed point concerns
the endpoint distribution, not the lifted source's fate.

The geometric \(3\to5\) transition must be kept separate:
degree-two Moore cycles are planar; the first cubic
Moore graph is Petersen, whose 10 vertices and 15
edges violate the planar girth-five bound \(5(10-2)/3\).
Its rooted-neighbor simplex is genuinely rank three,
as in the earlier rooted atlas. Neither Petersen nor
\(K_5\) is being drawn here as a planar unit-distance
witness. The common object is their named five-label
set and the change from intersecting to disjoint edges.

## 4. Escape, local certificates, and Collatz

**Brouwer versus the planar Jacobian.** On a compact
probability simplex a continuous self-map admits a
fixed point; it gives no lift return or inverse-path
bound without a retained escape coordinate. For a
complex Keller map \(F:\mathbb C^2\to\mathbb C^2\),
*properness* would supply the missing global step:
the nonzero Jacobian gives a local homeomorphism, a
proper local homeomorphism covers its target, and
\(\mathbb C^2\) is simply connected. The challenge is
exactly to rule out a sequence escaping to infinity
with bounded output, not another local Jacobian
computation. In the actual lattice carrier above,
Pell pairs \(p^2-2q^2=\pm1\) give unbounded triples
\((-q,-q,p)\) whose irrational planar images tend to
zero, even though that map is injective and all named
steps have length one. This is a concrete loss of
properness under projection. The analytic map
\((x,y)\mapsto(e^x\cos y,e^x\sin y)\) similarly has
positive Jacobian and nontrivial winding fibres, but
is **not polynomial** and is not a counterexample
to the planar complex conjecture. The archived
[Keller escape boundary calculation](planar_jc48_sep06_boundary_plumbing.md)
keeps more data (an actual nonproperness curve and
its infinity group), not supplied by the walk.

**TREE(3) versus three children.** The linked
[Hadwiger–Nelson release](https://github.com/elliotglazer/hadwiger-nelson-tree3/)
separates its paper argument and its verified extraction
bridge. Its TREE bound concerns a labelled-tree
well-quasi-order and growth restriction, not the
height of a full ternary branching tree. Here the 27
same-depth words are distinguishable as equally
long labelled paths, but that finite level says
nothing about the long bad sequences governed by
TREE(3). The explicit unit-distance box even has
chromatic number two; a plane coloring obstruction
would need other forced color relations, as in the
[complete metric port comparison](rank_geometry_metagraph_20261026/unit_distance/RESULT.md).
No stronger six- or seven-color statement is transferred.

**A sharp finite Collatz branch split in the same spirit.**
Use the shortcut map \(T\), and take \(x=2^r u-1\),
\(u>0\) odd. The first \(r\) steps are odd and end
at \(3^r u-1\). For any \(b\ge1\) there is a unique
odd residue of \(u\) modulo \(2^{b+1}\) giving
\(v_2(3^r u-1)=b\): solve
\[
             3^r u\equiv 1+2^b\pmod{2^{b+1}} .
\]
Thus after the *same* growing \(r\)-step word one
can realize an arbitrarily long division run, while
the adjacent admissible class \(b=1\) keeps the
long growth much less cancelled. For
\(b\ge \lceil r\log_2(3/2)\rceil+1\), the macrostep
ends strictly below the seed. At \(r=3\) the
multiplier really is \(27\), and the exact split
already occurs sooner: \(b=2\) means \(u\equiv7\bmod8\),
giving
\[
        64j+55\ \longmapsto\ 54j+47\quad(j\ge0)
\]
by the word \(11100\), whereas \(b=1\) means
\(u\equiv1\bmod4\) and the word \(1110\) is still
expanding. This is \(3^3\) as a multiplier; it is
not the record stopping time of the seed 27.
Likewise arbitrary initial all-odd words converge
as dyadic addresses to \(-1\), not to a positive
integer with perpetual growth. The recurrence
calculation is an actual example of why a correct
finite chamber forecast need not settle escape;
it does not prove that a given positive Collatz
seed ever reaches the favorable suffix. The
[shortest same-odd-count receipt](collatz_bulk_descent_receipts_square_spine_height_code_20261209.md)
is an additional constructive route on the same source,
not a stochastic inference.

## Replay

The finite control enumerates the 27 words and the
351 potential pairs in each unit-distance box, using
integer arithmetic for both norm tests. Run in Node.js.

~~~js
function walks(){
 const vs=[0,1,2,3,4],arc=(u,v)=>[1,2].includes((v-u+5)%5);
 const children=(u,v)=>vs.filter(w=>w!==u&&w!==v)
  .sort((x,y)=>(2*arc(u,x)+arc(v,x))-(2*arc(u,y)+arc(v,y)) ||
       (arc(x,y)?-1:1));
 let P=[{path:[0,1],B:[],triple:[3,4,5]}];
 const matrices=[[[1,-2,2],[2,-1,2],[2,-2,3]],[[1,2,2],[2,1,2],[2,2,3]],[[-1,2,2],[-2,1,2],[-2,2,3]]];
 for(let t=0;t<3;t++)P=P.flatMap(({path,B,triple})=>children(...path.slice(-2)).map((w,j)=>({path:[...path,w],B:[...B,j],triple:matrices[j].map(a=>a.reduce((z,v,i)=>z+v*triple[i],0))})));
 const ds=Object.create(null),us=Object.create(null);let directed=0;
 for(const {path} of P){let e=path.slice(-2),k=e.join("");
  ds[k]=(ds[k]||0)+1;k=[...e].sort().join("");us[k]=(us[k]||0)+1;
  directed+=path.slice(1).every((v,i)=>arc(path[i],v));}
 return {words:P.length,triples:new Set(P.map(x=>x.triple.join())).size,directed,ds,us};
}
function cube(){
 const V=Array.from({length:27},(_,i)=>[i%3,Math.floor(i/3)%3,Math.floor(i/9)]);
 let irr=0,rat=0,edges=0,defects=0;
 for(let i=0;i<27;i++)for(let j=0;j<i;j++){
  const [m,n,k]=V[i].map((x,s)=>x-V[j][s]);
  const want=Math.abs(m)+Math.abs(n)+Math.abs(k)===1;
  const a=m*m+n*n+k*k===1&&k*(m+n)===0;
  const b=(29*m+20*k)**2+(29*n+21*k)**2===29**2;
  if(a!==want||b!==want)defects++;
  irr+=a;rat+=b;edges+=want;
 }
 return {sites:V.length,irr,rat,edges,defects};
}
console.log(walks(), cube());
~~~
