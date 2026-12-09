# From Paley 3→27 to the Moore edge grid and the five Platonic sums

**PROVED:** the marked plane structure of Paley 27 and its seven
arc witnesses; a local transport into the degree-seven Moore graph
with a provably different second reading; a literal five-position
affine chart at an edge-grid cell; and the minimal fixed-index
exchange basis for all five Platonic figurate polynomials.
**FINITE-EXACT:** field, grid and coefficient-fibre replays.
Neither the remaining Moore existence problem nor the pure
Pollock additive-basis conjectures are solved here.

Inherit the [field/ring comparison at 27](collatz27_field_ring_folded_tournament_recursions_20261205/README.md),
[Hoffman–Singleton five-state crossing chart](moore_three_tournament_orders_20261130/PALEY.md),
[rooted Moore simplices](rooted_moore_simplex_berggren_zsigmondy_27_20261208.md),
[degree/diameter separation](moore_degree_condensation_fermat_voltage_20261206/README.md),
[figurative middle axes](pollock_middle_axes_20261203/AXES.md)
and [dyadic solid boundaries](pollock_4d_marked_boundaries_dyadic_repairs_local_16cell_20261209.md).
The new hinge is between *actual marked layers*: one distinguished
Paley witness and its six others, two opposite Moore readings of six
sites, and a third, five-position view. On the arithmetic side
we classify the fixed-index moves, not just isolated identities.

## 1. Paley 27 has a local 3→9→27 tower, but no global nine-block quotient

Write \(F=\mathbb F_{27}\) and orient \(x\to y\) if \(y-x\)
is a nonzero square. The square character is
\(z^{13}=\operatorname{Norm}_{F/\mathbb F_3}(z)\). Each affine
\(\mathbb F_3\)-line is a directed triangle: after choosing the
square direction \(d\) one goes \(x,x+d,x+2d,x\).
There are 13 directions and nine lines of each direction.

**Every affine plane of nine sites induces \(C_3[C_3]\).**
Restrict to a two-dimensional direction space. The out-directions
pick one from each pair \(d,-d\), four vectors in all. In
\(\mathbb F_3^2\) any such choice contains a unique affine line
of three vectors not through 0. To verify, choose two of the
vectors as a basis \(e_1,e_2\); the other two are signed
\(e_1+e_2\) and \(e_1-e_2\), and each of the four sign choices
has a collinear triple. Two such lines among four points would
share two points, hence coincide. The fourth vector lies on the
parallel line through 0 (the negative coset is forbidden).
Thus there is a unique **distinguished internal direction**:
its cosets are the three cyclic blocks, and the other three
out-directions make the cyclic quotient. This argument needs
translation-invariant orientation, not a nonexistent Paley
tournament over the size-nine field.

The direction-to-plane matching has a short formula. Put
\(P_0=\ker\operatorname{Tr}_{27/3}\). It contains
\(\mathbb F_3\), since \(\operatorname{Tr}(1)=0\) in
characteristic three. The Frobenius \(z\mapsto z^3\) preserves
\(P_0\) and its distinguished line. On any invariant
one-dimensional \(\mathbb F_3\)-line an order-three operator is
the identity, so the line is the fixed field \(\mathbb F_3\).
Multiplication by \(d\ne0\) is an automorphism or a converse
isomorphism and preserves the module structure. Therefore
\[
      d\mathbb F_3\quad\longleftrightarrow\quad
      d\,\ker\operatorname{Tr}_{27/3}
\]
is the marked incidence matching. The 13 square multipliers
act freely and transitively on both sets of directions:
the stabilizer of either subspace is trivial among squares
(for the trace plane use the nondegenerate trace pairing, or
use its unique distinguished line). Thus the 13-fold symmetry
respects the matching simultaneously.

The 39 affine planes each have 30 cyclic triples and 3159
directed Hamilton paths. For the latter, follow the cyclic
order of the three blocks with \(r_i\) nonempty visits to
block \(i\). Its ordered path-cover numbers at \(r_i=1,2,3\)
are \(3,6,6\). With total visits \(3,4,\ldots,9\), multiply
the appropriate three block numbers and allow three initial
blocks. The terms are \(81,162,324,648,648,648,648\).
For cyclic triples, a regular order-nine tournament has 30,
of which 12 are collinear. All noncollinear triples of
\(F\) live in a unique plane, so the full cyclic triangle
count is \(117+39\cdot18=819\).
Translations give 13 collinear orbits of size 9 and 26
noncollinear orbits of size 27, two per plane direction.
Square multipliers collect these into orbits of sizes
\(117,351,351\). This is an actual local tower, not a
lexicographic factorization of Paley 27. The full field
tournament has constant pair common-outneighbor count 6.
For a hypothetical proper module of size \(m>1\), regularity
forces \((27-m)/2\le6\) common outside wins, hence \(m\ge15\).
An outside vertex would then win or lose at least 15 times,
impossible at degree 13 in either direction. The lex tower
on \(\mathbb Z/27\mathbb Z\) does have the global modules;
it is the other, previously distinguished model.

## 2. Seven witnesses, one distinguished and two triples

For the arc \(0\to1\), let
\(W=\{z:1\to z\to0\}\). There are seven: of the 13 outgoing
neighbors of 1, six are common wins of 0 and 1.
The one collinear witness is \(-1\). Of the four planes
through \(\mathbb F_3\), exactly the trace-zero plane
treats that line as an internal block. In each of the other
three, 0 and 1 are in different blocks and the closing
witnesses are the three vertices of the third block:
the common collinear witness and two extra. This is an exact
\(1+3\cdot2\) address decomposition.

Frobenius \(F_3(z)=z^3\) and reflection \(r(z)=1-z\)
commute and preserve \(W\). In the normalized field, the six
off-line points have trace \(1\) or \(-1\), three in each:
the trace-zero plane has no off-line witness, and reflection
changes the trace sign. Frobenius rotates each triple, reflection
pairs them, and \(r F_3\) is a single 6-cycle on the six.
On the whole tournament reflection is a converse isomorphism,
not an automorphism. Also, reversing the marked arc destroys
seven cyclic triples and creates six: the six alternative
witnesses have \(0\to z\to1\). The exact local gain is a loss
of one, with *different* seven- and six-site supports.

## 3. The degree-seven edge grid changes the reading

Use a directed mark \((v,u)\) on an undirected edge of the
Hoffman–Singleton graph. The root acts on its seven neighbors
as the full \(S_7\); the ordered-edge stabilizer therefore
acts as \(S_6\) on
\(A=N(v)\setminus\{u\}\), and likewise on
\(B=N(u)\setminus\{v\}\).
Use the standard automorphism facts from
[the Hoffman–Singleton group and construction](https://aeb.win.tue.nl/drg/graphs/Hoffman-Singleton.html),
or the rank-three construction in the
[Majorana/HS paper](https://link.springer.com/article/10.1007/s10711-022-00738-y).
The underlying degree-seven graph can be built using
[Hafner's pentagon–pentagram incidence model](https://doi.org/10.37236/1830).
Both ordered-edge actions are faithful because the root
stabilizer acts as the full symmetric group on the
neighbors and has order \(7!\).

**The remaining 36 sites are an actual \(A\times B\) grid.**
There is no adjacency between a row mark \(a\) and a column
mark \(b\) (it would close a square through the central
edge), and their unique common neighbor is the cell
\((a,b)\). A cell is adjacent to its row and column marks.
Among the cells, it has a unique neighbor in each other row,
because it has a unique two-step path to that row mark.
Ditto each other column. None shares its row or column
(girth five). This proves the internal degree five and all
the matching rules without counting pictures.

**These two six-letter actions differ by the outer automorphism.**
If both were the same permutation action after a relabelling,
the ordered-edge group would act diagonally on the
grid. For two rows \(a,a'\), the matching of their columns
would commute with the pointwise stabilizer \(S_4\) of
those rows. Its restriction on the four other columns must
be the identity: it preserves the unique four-point orbit
and the centralizer of its full symmetric group there is
trivial. But the matching is fixed-point-free. Hence the two
faithful actions differ by an outer automorphism of \(S_6\).

Mark a bijection \(W\to N(v)\) with the distinguished witness
sent to \(u\). It transports the Paley six-clock into the
ordered-edge stabilizer. An outer automorphism exchanges
the transposition and triple-transposition classes: these
are the two classes of involutions of size 15, and preserving
transpositions would preserve and permute the six maximal
five-element stars in their noncommutation graph, making
the automorphism inner. The cube of a 6-cycle is a triple
transposition, so its image has order six and cube a
transposition. Therefore the clock does **not** stay a
6-cycle at the opposite reading: its cycle type is
\[
                  6\quad\longmapsto\quad 3+2+1 .
\]
Likewise its square, the two 3-cycles, becomes one 3-cycle
and three fixed points. This is a faithful *local marked*
transport, not an embedding of the whole Paley symmetry
group: the order-13 square multiplier cannot act faithfully
in the Hoffman–Singleton group of order \(252000\).

### From a six-by-six grid to five actual local positions

The row stabilizer \(S_5\) acts transitively on the six
columns. Indeed its action is faithful; an intransitive
faithful action of \(S_5\) on six points must have orbit
pattern \(5+1\) (actions of size \(<5\) kill \(A_5\)).
Then it would be a column point stabilizer, making the two
\(S_6\) actions equivalent on all points, already excluded.
Consequently a cell stabilizer has order \(720/36=20\).
It acts faithfully on the five other rows and its Sylow
5-subgroup is normal. In \(S_5\) the normalizer of a 5-cycle
has order 20 and is the affine group of \(\mathbb F_5\).
It follows that the cell's **five actual neighbors**, indexed
by those rows, carry an affine five-point action. In an
arbitrary degree-\(d\) diameter-two Moore graph the analogous
cell degree is \(d-2\) and the nonprincipal eigenvalue gap is
\(\sqrt{4d-3}\); these coincide only at nontrivial \(d=7\).
This explains why the number five has two distinct exact
readings at this graph.

The grid graph also has distance shells \(1,5,20,10\) and
144 pentagons. After the first two shells, the ten remaining
sites share the original row or column (already having their
outside-grid common neighbor). For a target in that row,
take a neighbor in a different column from the target; its
unique common neighbor with the target is in the grid.
This shows distance three. A distance-two site has precisely
two neighbors in the third shell, by the matching to the
root cell's row and to its column. It has one parent and
degree five, leaving two same-shell neighbors. Thus there
are 20 edges in shell two and each closes a pentagon at the
root; counting over 36 roots gives 144. The sharply
two-transitive five-point action implies exactly two such
pentagons for each pair of root directions, not just the
appropriate average.

### What the five directions do and do not say about solids

Independently, regular \(\{p,q\}\) angular closure compares
\(1/p+1/q\) with \(1/2\). Equality gives
\((3,6),(4,4),(6,3)\), the three Euclidean tilings. Strict
inequality \(>\) gives the five spherical regular pairs
\((3,3),(3,4),(4,3),(3,5),(5,3)\).
These aren't Moore degrees: the tiling vertex degrees
are \(6,4,3\), and the Platonic ones are \(3,4,5\).
On the actual affine grid directions, choose an origin
and a unit. Then \(\{0,\pm1\}\subset\mathbb F_5\) gives a
marked three-to-five inclusion with duality \(x\mapsto-x\).
The invariant center can read square \(\to\) tetrahedron,
the old pair triangular/hexagonal \(\to\) octahedron/cube,
the new pair icosahedron/dodecahedron. The arithmetic step
\(x\mapsto2x\) swaps the two nonzero pairs and its square is
duality. Also \(\{\pm1\}\) and \(\{\pm2\}\) really are the
pentagon and pentagram difference sets used in the classical
Hoffman–Singleton construction. This supplies a *paired
direction model* of the three-to-five transition after
marking; it is not the cause of the angle inequality or an
identification of a Moore graph with a Platonic solid.
The separate degree-2 infinite odd Moore cycles versus
cubic Petersen condensation are developed in the
[rooted simplex and disjoint-face atlas](rooted_moore_simplex_berggren_zsigmondy_27_20261208.md).

## 4. Pollock: exactly three shortest shape trades, and a fourth move forced by octahedra

Use the usual positive-index Platonic figurate numbers, with
\(T(n)=\binom{n+2}{3}\), \(O(n)=(2n^3+n)/3\), and
\(C(n)=n^3\) for tetrahedra, octahedra and cubes; \(I,D\)
denote icosahedra and dodecahedra. The polygonal axis is
\(P_m(n)=n+(m-2)\binom n2\); a simplex step raises the
binomial degree. In the two-coordinate lattice
\((\binom n2,\binom n3)\) the dual solid axes have primitive
directions \((1,1)\), \((2,3)\). **Their determinant is one.**
Thus the two readings work integrally, not just with rational
renormalization. Set
\[
 U=\binom n2+\binom n3=\frac{n^3-n}{6},
 \qquad
 V=2\binom n2+3\binom n3=\frac{n^2(n-1)}2.
\]
Relative to the common linear term \(n\), the five polynomials
are encoded by
\[
 \begin{array}{c|rrrrr}
 &T&O&C&I&D\\\hline
 U&4&4&6&0&0\\
 V&-1&0&0&5&9
 \end{array}
\]
(by expanding the ordinary Platonic formulas).
In particular the self-dual tetrahedron has transverse
coordinate \(-1\), not zero. The cube–octahedron and
icosahedron–dodecahedron differences run on independent
integral axes; the angle fold alone would not reveal that.

A **fixed-index shape exchange** preserves both term count and
the total **as a polynomial identity in \(n\)**. It can thus
be used uniformly at any one positive index. The shortest
nontrivial such exchanges have exactly five terms on each
side, and up to reversal there are precisely three:
\[
\begin{array}{ll}
 A:&4T+D=4O+I,\\
 B:&T+2C+2I=4O+D,\\
 C_0:&2C+3I=3T+2D .
\end{array}                                                     \tag{1}
\]
Not just identities: **the unique minimal reusable dictionary**
of exchanges connecting *all* nonnegative coefficient fibres
consists of these three plus
\[
                 E:\quad 5T+2C+I=8O.                         \tag{2}
\]
In particular the least universal move budget in this
fixed-index, term-count-preserving problem is **eight**.

### Proof of the exchange and connectivity claims

The difference vector of inventories, in the displayed
column order, has the form
\[
 (5s+4d,\ -8s-4d,\ 2s,\ s-d,\ d),\qquad s,d\in\mathbb Z.
\]
Use sign reversal to take \(s\ge0\). If \(s=0\) the only
primitive vector is \(A\); its budget is five. For \(s\ge2\),
the total of absolute coefficients is at least \(6s\):
the first two sum to \(-3s\), the last two sum to \(s\),
and the center is \(2s\). Its budget is therefore at least
six. For \(s=1\), \(d=-1,-2\) give \(B,C_0\). At \(d\ge0\)
the magnitude of the octahedral coefficient is at least
eight. At \(d\le-3\) the positive cube, ico and octa
coefficients sum to at least \(2+4+4=10\).
This proves exactly (1) as the shortest exchanges.

To connect arbitrary nonnegative inventories with equal data,
split the difference into sign-compatible moves.
In the half-plane \(s\ge0\) the coefficient-zero boundary
rays, ordered from bottom to top, are
\((0,-1),(1,-2),(4,-5),(1,0),(1,1),(0,1)\).
Insert \((2,-3),(3,-4)\) between the second and third rays,
and \((1,-1)\) between the third and fourth. Every consecutive
pair in this refined list has determinant one. Hence every
lattice difference in a sign chamber is a nonnegative
integer sum of its bounding refined rays. The corresponding
conformal moves can be applied without any inventory being
negative. Up to signs, the refined ray moves are \(A,C_0,B,E\)
and the four comprising \(C_0+jB\) for \(j=1,2,3\), and
\(E+A\). The composite moves can be executed with the four
dictionary moves even when their decompositions are not
conformal: for \(C_0+jB\), start on its cube/icosahedral side,
use \(C_0\) once to supply three tetrahedra, then \(B\)
exactly \(j\) times; its inputs are visibly available.
For \(E+A\), start with \(12O\), use \(E\) on eight,
then \(A\) on the remaining four and the \(I\) just gained.

For necessity, the three size-five fibres in (1) have
\((U,V)\)-coordinates \((16,5),(16,9),(12,15)\), hence each
has exactly its shown two inventories: any other collision
at that size would have to be one of (1), whose three
coordinates are distinct. Also pure \(8O\) has exactly one
other inventory in its fibre. From pure octahedra to a
replacement, all four other coefficients must be nonnegative,
so \(i=s-d\ge0,d\ge0\), and the number of octahedra removed
is \(8i+12d\). The only nonzero pair available at total
eight is \((i,d)=(1,0)\), giving \(E\). These four moves
are therefore individually indispensable. This also gives
a sharp homogeneous asymmetry: pure \(T,C,I,D\) never have a
same-index universal exchange at any budget, since their
coefficient points are extreme; \(O\) is the only one
which does, first at eight. For \(I\) use minimal \(U=0\)
and then minimal \(V\) on that face; the other extremes
are apparent from the table.

This does not compress eight pure octahedral terms into seven
pure octahedral terms, nor produce missing pure tetrahedral
heights. It gives the exact local rewiring law for mixed
shape inventories, and explains why a pure additive-basis
proof needs an index-changing operation, not just duality.


### Why the five-point duality does not preserve the five polynomials

The marked \(\mathbb F_5\) chart matches geometric duality, but
there is **no nontrivial permutation of the five solid labels**
preserving all fixed-index polynomial exchange fibres.
Indeed \(O\) is intrinsically the only homogeneous palette
admitting a nontrivial exchange, so any such permutation
fixes it. Its unique eight-term alternative \(5T+2C+I\)
then identifies \(T,C,I\) by their multiplicities and forces
\(D\) as well. In particular the affine quarter-turn of the
Moore direction chart cannot act as a symmetry of the
figurate arithmetic simply by renaming pieces.

There is an exact repair instead of that incorrect symmetry.
For an inventory \((t,o,c,i,d)\) retain the two differences
\(o-c\) and \(i-d\) after folding the dual pairs. Swapping both
pairs changes the polynomial by
\[
                    2(o-c)U+4(i-d)V .
\]
Because \(U,V\) are independent, this vanishes identically
exactly when both differences vanish; recording either
one alone cannot determine the correction. Thus the missing
directional information is two integer registers with
different step sizes, not a fifth common orientation sign.
At many different indices one must also retain the weighted
versions \(\sum_O U(n)-\sum_C U(n)\) and
\(\sum_I V(n)-\sum_D V(n)\) if the two axes are to be
preserved separately. Equality accidentally at a single
numeric height can have more solutions.

### A tournament realization of the two pure height readings

For odd regular tournaments of order \(2k+1\), the maximum
cyclic triangle count is
\(\tau(2k+1)=\sum_{j=1}^k j^2=U(k)+U(k+1)\). At even order
\(2k\), the near-regular maximum is \(\tau(2k)=2U(k)\)
by the earlier [score calculation](blue_loop_1_2_4_24_88_288_radix_terrace_decoder_20261209.md).
The consecutive odd maxima add to
\(\tau(2k-1)+\tau(2k+1)=O(k)\); their ordered tournament join
has exactly that many triangles, since cross-component
arrows cannot appear in a triangle. The tetrahedral value is
a literal orbit count: delete 0 from any regular circular
tournament with signed antipodal converse, or from \(P_{27}\).
The remaining scores split evenly between \(k,k-1\), and its
fixed-point-free anti-involution pairs the cyclic triples.
At \(k=13\) the Paley 27 height is 819, deletion gives
728 triangles in 364 free pairs, and adding the other odd
regular height \(\tau(25)=650\) gives octahedral \(1469\).
These are assertions about cycle counts; \(3159\) above
was a different, genuine Hamilton-path count on a plane.

There is even a local unit calibration: in an odd regular
block, any reversal of an arc loses one triangle, so a
matching lets one shave \(0,\ldots,k\) units independently.
In the even reflected block after deleting 0, choose a
matching inside one score class and reverse its reflected
mate arcs too. Both ends of each arc had equal scores and
no vertex meets another chosen arc; the total falls by
two per paired switch, so the orbit readout falls by one.
At Paley 27 this gives the exact integers \(364-j\),
\(0\le j\le6\), in the marked deformation. These deformed
readouts are not guaranteed to be figurate numbers, so
this unit control does not by itself fill a Pollock
additive basis.

## Reproduction

The field check uses \(\mathbb F_3[\alpha]/(\alpha^3-\alpha-1)\);
the displayed integers encode coefficients in base three.
It checks all 13 plane directions (translations give all
39 affine planes). The grid replay verifies all 36 centered
distance rows and the 144 pentagons. The trade replay
enumerates all nonnegative inventories through budget 18
and checks that the four displayed moves connect each
coefficient fibre. The proof is independent of that cutoff.
Run with Node.js.

~~~js
function test() {
 const E=Array.from({length:27},(_,n)=>[n%3,Math.floor(n/3)%3,Math.floor(n/9)]);
 const mod=x=>((x%3)+3)%3, enc=a=>mod(a[0])+3*mod(a[1])+9*mod(a[2]);
 const add=(a,b)=>enc(E[a].map((d,i)=>d+E[b][i]));
 const neg=a=>enc(E[a].map(d=>-d));
 function mul(a,b){let t=[0,0,0,0,0];
  for(let i=0;i<3;i++)for(let j=0;j<3;j++)t[i+j]+=E[a][i]*E[b][j];
  for(let j=4;j>=3;j--){t[j-3]+=t[j];t[j-2]+=t[j];}
  return enc(t);}
 function pow(a,b){let x=1;for(let i=0;i<b;i++)x=mul(x,a);return x;}
 const tr=a=>add(a,add(pow(a,3),pow(a,9)));
 const sq=new Set(E.slice(1).map((_,i)=>pow(i+1,2)));
 const arc=(x,y)=>sq.has(add(y,neg(x)));
 const H=E.map((_,i)=>i).filter(x=>tr(x)===0);
 const W=E.map((_,i)=>i).filter(x=>arc(1,x)&&arc(x,0));
 const rho=x=>add(1,neg(x)),f=x=>pow(x,3);
 let orbit=[],s=W.find(x=>x!==2);
 while(!orbit.includes(s)){orbit.push(s);s=rho(f(s));}
 const line=new Set([0,1,2]);
 const planes=new Map();
 for(let a=1;a<27;a++)for(let b=1;b<27;b++) {
  const P=[...new Set([0,1,2].flatMap(i=>[0,1,2].map(j=>add(mul(a,i),mul(b,j)))))].sort((x,y)=>x-y);
  if(P.length===9)planes.set(P.join(),P);
 }
 function h(P){let n=P.length,F=Array.from({length:1<<n},()=>Array(n).fill(0));
  for(let i=0;i<n;i++)F[1<<i][i]=1;
  for(let m=1;m<(1<<n);m++)for(let i=0;i<n;i++)if(F[m][i])
    for(let j=0;j<n;j++)if(!(m>>j&1)&&arc(P[i],P[j]))F[m|1<<j][j]+=F[m][i];
  return F.at(-1).reduce((x,y)=>x+y,0);}
 const hists={};for(const P of planes.values()){let x=h(P);hists[x]=(hists[x]??0)+1;}
 const pp=[...planes.values()].filter(P=>P.includes(1)).map(P=>P.filter(x=>W.includes(x)));
 return {H,W,orbit,hists,pp,offTrace:W.filter(x=>x!==2).map(x=>[x,tr(x)])};
}
function testMore(K) {
 const f=z=>((z%5)+5)%5;
 const G=Array.from({length:50},()=>[]);
 function add(i,j){if(!G[i].includes(j))G[i].push(j);if(!G[j].includes(i))G[j].push(i);}
 for(let a=0;a<5;a++)for(let x=0;x<5;x++){
  add(5*a+x,5*a+f(x+1));add(25+5*a+x,25+5*a+f(x+2));
  for(let b=0;b<5;b++)add(5*a+x,25+5*b+f(x+a*b));
 }
 const v=0,u=1, rows=G[v].filter(x=>x!==u), cols=G[u].filter(x=>x!==v);
 const S=G.map((_,i)=>i).filter(i=>i!==v&&i!==u&&!rows.includes(i)&&!cols.includes(i));
 const H=new Map(S.map(i=>[i,G[i].filter(j=>S.includes(j))]));
 const walks={};let cyc5=0;
 for(const x of S){
   let m=new Map([[x,0]]),q=[x];
   for(const y of q)for(const z of H.get(y))if(!m.has(z)){m.set(z,m.get(y)+1);q.push(z);}
   const d=Array.from({length:1+Math.max(...m.values())},()=>0);
   for(const j of m.values())d[j]++;
   walks[d]=(walks[d]??0)+1;
   function walk(w){if(w.length===5){if(H.get(w.at(-1)).includes(x))cyc5++;return;}
     for(const y of H.get(w.at(-1)))if(!w.includes(y))walk([...w,y]);}
   walk([x]);
 }
 const moves=[[4,-4,0,-1,1],[1,-4,2,2,-1],[-3,0,2,3,-2],[5,-8,2,1,0]];
 const states=[], M=K;
 for(let m=0;m<=M;m++){
  const map=new Map();
  for(let t=0;t<=m;t++)for(let o=0;o<=m-t;o++)for(let c=0;c<=m-t-o;c++)for(let i=0;i<=m-t-o-c;i++){
   const d=m-t-o-c-i, w=[t,o,c,i,d], id=[4*t+4*o+6*c,-t+5*i+9*d].join();
   const a=map.get(id)??[];a.push(w);map.set(id,a);
  }
  for(const a of map.values()){let q=[a[0]], seen=new Set([a[0].join()]);
   for(const w of q)for(const v of moves)for(const s of [-1,1]){
    let y=w.map((x,i)=>x+s*v[i]),u=y.join();
    if(!seen.has(u)&&y.every(z=>z>=0)){q.push(y);seen.add(u);}
   }
   if(seen.size!==a.length)throw Error('fiber disconnected');
  }
  states.push([m,map.size,[...map.values()].filter(a=>a.length>1).length]);
 }
 return {size:S.length,walks,cyc5:cyc5/10,states};
}
console.log(test());
console.log(testMore(18));
~~~
