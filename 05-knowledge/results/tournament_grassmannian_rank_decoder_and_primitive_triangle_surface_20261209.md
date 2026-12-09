# Tournament Grassmannians inside the real Grassmannian: an exit rule and a primitive intersection

**PROVED:** disjoint tournament-selected affine pieces in the ordinary
Grassmannian; a rank-oracle decoder and shortest repair; a positive
renormalized defect with an exact cyclic-triangle term; a torus-stratum
interpretation and a genuine two-factor primitive intersection on its
minimal obstruction. **FINITE-EXACT:** complete binary-field controls
through five labels. None of this constructs the arithmetic surface
over \(\mathbb F_1\), proves RH, or implies \(\mathrm P=\mathrm{NP}\).

This advances the concurrent [tournament correspondence surface](tournament_f1_correspondence_surface_20261209.md).
That paper starts with abstract disjoint affine pieces and obtains a
composition/trace form by putting correspondences on a product of
labelled curves. Here the pieces actually sit in the Grassmannian.
Its *missing* locus has intrinsic marks and supplies its own
rank-one/rank-two surfaces, rather than requiring an externally
chosen curve for this part. Its result on the need for a Frobenius
norm identity remains a separate obligation. Related inputs are the
[marked \(q=1\) derivatives](prescribed_start_primegame_f1_20261203/F1.md),
[the half-pair fibre mark](f1_golden_half_pair_metagraph_20261201/README.md),
[the even/odd arrangement decoder](chanpak_even_odd_order_bucket_arrangement_20261209.md),
and the [signed six-phase radix clock](blue_loop_1_2_4_24_88_288_radix_terrace_decoder_20261209.md).

## 1. The pieces really do embed

Let \(T\) be a labelled tournament on \(V\), \(|V|=n\), and fix
\(0<k<n\). Work over a field \(K\), and for \(|S|=k\) use the
usual Grassmannian coordinate chart where projection to \(K^S\)
is invertible. A \(k\)-plane there is uniquely the graph of
\(A:K^S\to K^{V\setminus S}\). Keep the coordinate \(A_{ys}\)
free precisely when \(s\to y\), and set it to zero otherwise.
Call this actual locally closed piece \(U_S(T)\). Over an
ordinary finite field of order \(q\) it has \(q^{e_T(S)}\) points,
where
\[
 e_T(S)=\#\{s\to y:s\in S,\ y\notin S\}
       =\sum_{s\in S}d_T^+(s)-\binom{k}{2}.
\]
It has the opposite arc convention to the cut in the concurrent
paper; replace \(T\) by its converse to convert. Annihilator
duality interchanges \(U_S(T)\) with \(U_{S^c}(T^{\rm op})\):
the appropriate graph matrix becomes \(-A^\top\).

**Disjointness and a stronger inverse.** Given a \(k\)-plane \(W\),
choose a matrix with row space \(W\), and view its columns as a
rank-\(k\) representable matroid \(M\). A set \(S\) indexes a
coordinate chart containing \(W\) iff it is a basis. In that
chart \(A_{ys}\ne0\) iff \(S-s+y\) is a basis. Thus eligibility
is the test that every allowable exchange from \(s\in S\) to
\(y\notin S\) has \(s\to y\). Write \(I(v)=\{u:u\to v\}\).
If an eligible basis exists, its elements are **exactly**
\[
 B_T(M)=\{v:r_M(I(v)\cup\{v\})>r_M(I(v))\}.                  \tag{1}
\]
For \(v\notin S\), every nonzero coordinate of its expansion in
\(S\) comes from \(I(v)\); the column is in their span, including
when it is zero. If \(v\in S\), each in-neighbor has zero
\(v\)-coordinate in the \(S\) frame, either because it is another
basis element or because its exchange with \(v\) is forbidden.
Thus \(v\) is not in their span. This also works with closure in an
arbitrary matroid: if \(v\in S\), all of \(I(v)\) lies in
\(\mathrm{cl}(S-v)\); if \(v\notin S\), the fundamental circuit
apart from \(v\) is contained in \(I(v)\).
It proves uniqueness as well as disjointness. Consequently
\[
 P_{T,k}(q)=\sum_{|S|=k}q^{e_T(S)}
\]
is not just an abstract list: it counts a specific constructible
subset of the ordinary Grassmannian over every finite field.

For transitive \(T\) these are exactly Schubert cells
(echelon form in the order of the vertices); their sum is
\({n\brack k}_q\). For any \(T\), \(P_{T,k}(1)=\binom nk\)
since each piece has exactly one coordinate basepoint.
Relabelling acts naturally by \(S_n\) on the chart construction
*with \(T\) relabelled*. At fixed \(T\), only orientation-preserving
relabellings are its symmetries. This is the coordinate/Weyl
shadow of [Lorscheid's Tits–Weyl construction](https://arxiv.org/abs/1201.1324);
there is no assertion of an ordinary field with one element.

## 2. A rule, not a compactness argument

To decode a presented \(W\), compute (1) by two rank tests per
vertex. Test whether it is a basis, then read its graph matrix
and test the allowed entries. This accepts exactly the covered
planes or certifies no eligible basis exists. The second test
is necessary: already over \(\mathbb F_2\), with columns
\((1,0),(0,1),(1,0),(1,1)\), and all comparisons in ascending
order except \(3\to0\), the candidate is \(\{0,1\}\), a basis,
but the column labelled 3 has forbidden nonzero 0-coordinate.
Everything here is polynomial in the matrix input, by Gaussian
elimination over the explicitly presented field. It is a
rank-query rule in the matroid formulation; no search through
\(\binom nk\) bases is needed.

**Shortest repair.** If an eligible \(S\) exists and another basis
\(B\) is presented, choose \(x\in S\setminus B\). Express each
basis in the other. The \(x,x\) entry of the product of these
inverse change-of-basis matrices is 1. Some \(y\in B\setminus S\)
therefore has both a nonzero \(y\)-coordinate in \(x\) and a
nonzero \(x\)-coordinate in \(y\). (A common basis element has
zero \(x\)-coordinate in \(S\).) Both opposite exchanges are
legal. Eligibility of \(S\) forces \(x\to y\), so replacing
\(y\) by \(x\) is a preferred move. The exact number of moves
is \(|S\setminus B|\), which is shortest since one exchange
corrects at most one missing basis element. It is also a uniform
bound of \(k\) on **instances with an exit**.

There really are instances without an exit. Given a directed
triangle \(C\), freeze \(k-r\) coordinate axes outside it and
choose a rank-\(r\) plane with full nonsingular coordinate
projections inside it (\(r=1\) or 2, with
\(0\le k-r\le n-3\)). For \(r=1\) take the line \((1,1,1)\);
for \(r=2\) take the kernel of \(x+y+z\). In rank one an
eligible pivot would beat both others, in rank two the omitted
site would lose to both. Neither occurs. This supplies a
literal counterwitness from a cyclic triangle, in every rank
and field. Conversely triangle-free \(T\) is transitive/has
the Schubert covering. Hence the covering is full in any
nontrivial rank **iff** it is full in all of them, **iff** \(T\)
is transitive.

This is the finite version of the contrast in *Alice and the
Cube*: a bound, a witness, and a rule producing shortest moves
are different certificates. The [TREE(3) Hadwiger–Nelson release](https://github.com/elliotglazer/hadwiger-nelson-tree3/)
itself distinguishes its paper bound and its verified extraction
bridge; the listed formal stages should not be treated as an
explicit minimal witness or as a tournament theorem. Our rank
rule applies only because eligibility supplies (1); finiteness
or compactness cannot make it a SAT algorithm, and a finite or
compact state space need not have an exit at all.

## 3. A constructive positive defect, with the exact \(q=1\) term

Let \(\mathcal D_{T,k}\) be the complement of the union of the
pieces in the actual Grassmannian. Put
\[
  D_{T,k}(q)={n\brack k}_q-P_{T,k}(q).
\]
It is positive at each \(q>1\) when \(T\) is not transitive.
Much more is true:
\[
 \boxed{D_{T,k}(q)=(q-1)^2 R_{T,k}(q),\quad
  R_{T,k}\in\mathbb Z_{\ge0}[q],\qquad
  R_{T,k}(1)=\binom{n-2}{k-1}c_3(T).}                    \tag{2}
\]
Here \(c_3\) is the number of directed triangles. Unlike an
unlabelled Gram construction, this comes from an explicit repair
on the **input** tournament.

If \(u\to v\) with \(a=d_u\le b=d_v\), reverse that arc. It
decreases \(c_3\) by \(b-a+1\) because
\(c_3=\binom n3-\sum_i\binom{d_i}{2}\). If no such arc exists,
all arcs go from strictly larger score to strictly smaller
score and the tournament is transitive. The rule terminates
in at most \(c_3(T)\) steps and gives the actual edits.
For each \((k-1)\)-set \(L\) disjoint from \(u,v\), pair
\(L+u,L+v\); sets containing both or neither are unchanged
in the exponent. With
\(m=e_{T'}(L+u)=\sum_{i\in L}d_i+a-1-\binom{k}{2}\ge0\),
the pair's contribution to \(P_{T',k}-P_{T,k}\) is
\[
 q^m+q^{m+b-a+2}-q^{m+1}-q^{m+b-a+1}
   =(q-1)^2q^m(1+q+\cdots+q^{b-a}).
\]
Summing along the actual edit path proves positivity in (2).
At \(q=1\) each repaired triangle contributes once for every
\((k-1)\)-set after removing two endpoints. The square factor
means that count and first derivative at one cannot detect the
obstruction; the second derivative can. At the top triangle
terrace of an even blue loop (size \(2j\)), the previous
exact theorem identifies \(c_3=2\binom{j+1}{3}\), so the
renormalized leading defect is exactly
\(2\binom{2j-2}{k-1}\binom{j+1}{3}\). This is a quantified bridge
to the tetrahedral counts, not an additive Pollock implication.

Equation (2) also holds as an identity of classes in
\(K_0(\mathrm{Var}_K)\) with \(q\) replaced by
\(\mathbb L=[\mathbb A^1]\): both sums are from actual decompositions
and \(\mathbb L-1=[\mathbb G_m]\). Thus the class of the defect is a
nonnegative sum of classes \(\mathbb G_m^2\times\mathbb A^a\).
This is **not** yet a geometric partition of the complement into
those pieces via the degree-flip sequence. The difference between a
positive formula and an actual stratification matters. In the
comparison with [McCormick's volume paper](https://arxiv.org/abs/2612.12750),
our analogue is the renormalization that exposes a nonnegative
geometric defect and an exact rigidity criterion, not a transfer
of scalar curvature, mass, or three-manifold arguments.

## 4. The first missing cells have a genuine two-factor surface

There is a geometric explanation for the same coefficient in (2).
Stratify the ordinary Grassmannian by its labelled nonzero Plücker
support (the representable matroid). On each stratum choose any
one of its bases, in a fixed deterministic order. Its graph matrix
has a fixed bipartite pattern of nonzero entries. Diagonal scaling
of ambient coordinates changes an entry by the ratio of the two
endpoint scalars. Choose a spanning forest of this support graph
on all \(n\) sites, including isolated sites. Each tree entry can
be uniquely normalized to 1 by choosing scalars outward from a
root, and multiplying them back restores the original matrix.
The stratum is accordingly isomorphic to
\[
 (\mathbb G_m)^{\,n-c}\times Y,
\]
where \(c\) is the number of support components and \(Y\) is the
matrix locus with the forest entries fixed to 1. This construction
is defined by algebraic products and inverses of nonzero entries.
All other Plücker zeros and nonzeros are preserved by diagonal
scaling. Eligibility is constant on the stratum, since it uses
just the exchange pattern. The matrix and rank split over the
components. If every component has at most two sites, the plane
is covered: isolated sites are forced pivot or forced unused;
a pair is a rank-one two-site line, so choose the winner as its
basis site. Thus every missing stratum has at least two forest
coordinates.

At forest exponent two, the only missing type is one connected
triple and otherwise isolated sites; two connected pairs are
covered. A connected triple gives either the rank-one or rank-two
uniform matroid on three sites, with its entire stratum exactly
\(\mathbb G_m^2\). The triple must be cyclic; otherwise it also
has an eligible basis. For a given directed triangle the number
of exterior choices (allowing the valid ranks \(r=1,2\)) is
\(\binom{n-3}{k-1}+\binom{n-3}{k-2}=\binom{n-2}{k-1}\).
This gives the **same** leading term from actual cells, with
labels retained. All higher forest strata carry a factor
\((\mathbb L-1)^3\) in their classes. One need not cancel a
possible zero divisor in the Grothendieck ring to see (2): the
polynomial proof was independent.

There is a sharp caveat one rank higher. The all-nonzero
Plücker stratum \(U_{2,4}\) in \(\mathrm{Gr}(2,4)\), for any
strong 4-tournament, is wholly missing: a source basis would
have to beat both other sites from both its chosen sites.
Normalize in the chart with columns \(e_1,e_2,(1,1),(1,\lambda)\)
after dividing out its three forest coordinates. The remaining
parameter is \(\lambda\ne0,1\), so the stratum is
\(\mathbb G_m^3\times(\mathbb A^1\setminus\{0,1\})\), contributing
\((q-1)^3(q-2)\). It has no binary-field points, but appears
over \(\mathbb F_3\). You cannot interpret every single marked
stratum as a positive union of free affine factors times tori
with field-independent assignments. The global positivity in
(2) can require multiple strata. This is the first concrete
place in this construction to keep the cross-ratio register.

### A rank-one/rank-two intersection for each minimal defect

For a fixed cyclic triple (and fixed exterior axes), the two
local rank models have closures \(\mathbb P^2\) and the dual
plane of normals, respectively. The complement of their
coordinate boundaries is the same split two-torus in its two
frames. Use the equivariant **coordinate inversion** from the
line frame to the normal frame,
\[
 [x:y:z]\longmapsto [yz:xz:xy].
\]
This is not the annihilator map; it is equivariant for diagonal
scalings acting inversely on normals. Let \(X_C\) be the closure
of its graph in the actual product \(\mathbb P^2\times
(\mathbb P^2)^\vee\). It is the ordinary blow-up of
\(\mathbb P^2\) at the three coordinate points: the map's base
ideal \((xy,xz,yz)\) is the reduced coordinate-point ideal
locally, and the graph of its defining linear system is that
blow-up. This is the [degree-six del Pezzo hexagon](https://doi.org/10.1112/jlms.12905).
Its boundary consists of the three exceptional curves and the
three strict transforms of boundary lines. It is an alternating
six-cycle; e.g. each exceptional meets the two lines through its
center and the strict line transforms are mutually disjoint.
Its six corner flags are the six ordered choices of two of
three labels, giving an actual \(S_3\)-mark. Here the hexagon
is a surface boundary, not a Mac Lane pentagon and not merely
six appearances of a named integer.

On \(X_C\) write \(H\) for the first plane hyperplane pullback
and \(E_i\) for the exceptional classes. The pullbacks of the two
polarizations are \(H_1=H\) and \(H_2=2H-E_1-E_2-E_3\).
Use \(H^2=1,\ H\cdot E_i=0,\ E_i\cdot E_j=-[i=j]\).
The simultaneous primitive integral classes are exactly
\[
 \{a_1 E_1+a_2 E_2+a_3 E_3:\ a_1+a_2+a_3=0\}.
\]
Their pairing is **negative definite**, and its negative
in the basis \(E_1-E_2,E_2-E_3\) is
\(\left(\begin{smallmatrix}2&-1\\-1&2\end{smallmatrix}\right)\).
This is geometric \(A_2\) positivity on classes visible to
both factors of a triangle's obstruction surface. No Gram
matrix has been prescribed after the fact. The oriented
triangle rotates the labels with order three, an isometry
of this primitive lattice; its negative has order six.
Over \(\mathbb F_q\), compose the rotation with the ordinary
\(q\)-power Frobenius of this split surface. Pullback on line
bundles multiplies their classes by \(q\); hence the two
primitive eigenvalues are \(q\,\zeta_3,q\,\zeta_3^2\), with
absolute value \(q\). This is the surface's weight-two piece,
not weight one or a global arithmetic zero theorem. At arbitrary
rank the copies of this surface catalogue are indexed by the
actual low-defect spots, not glued into a global surface here.


**A point-count trace on the same marked surface.** Let \(\rho\) be
the cyclic label rotation and \(F\) the \(q\)-power map. For
\(Q=q^m\), the fixed-point count of \((\rho F)^m\) on \(X_C\) is
\[
 1+Q^2+Q\big(2+\zeta_3^m+\zeta_3^{2m}\big).
\]
If \(3\mid m\), the strata are split: the open torus contributes
\((Q-1)^2\), six punctured boundary curves contribute \(6(Q-1)\),
and the six corners contribute 6. Otherwise no boundary stratum
is setwise fixed. The first projection identifies the open
torus with the nonzero-coordinate points of the plane. For the
semilinear cyclic fixed-point equation one can scale coordinates
to remove its common factor (solve the scalar \((Q-1)\)-power
equation over the algebraic closure). Its points are then
parameterized, up to inverse rotation, by
\([a:a^Q:a^{Q^2}]\) with \(a\in\mathbb F_{Q^3}^{\times}\), modulo
\(\mathbb F_Q^\times\), giving \(Q^2+Q+1\).
Thus the same negative primitive intersection lattice contributes
the \(Q(\zeta_3^m+\zeta_3^{2m})\) term, while the two plane classes
supply \(2Q\). This is a genuine toy counterpart of the
point-count normalization, not just a norm attached to an unrelated
matrix.

Conversely **the positive aggregate defect polynomial is not
itself such a spectral factor**. For a regular five-vertex
tournament and \(k=2\), all ten cut exponents are 3. Substitution
in (2) gives \(R(q)=q^4+3q^3+7q^2+3q+1\). Its quotient by \(q^2\)
as a function of \(y=q+q^{-1}\) is \(y^2+3y+5\), with no real zero,
so none of its four roots lies on the unit circle. Even strong
coefficient positivity and reciprocal symmetry of the *correct*
defect count do not supply a pure-weight operator. The local
surface with an actual trace does; extension beyond these
marked strata is a different problem.

The aggregate scalar \(R(1)\) forgets which triples are cyclic.
The **marked** rank-one obstruction tori, or the marked
exponent-two tori in any rank, recover all the cyclic triple
labels. The [previous arrangement theorem](chanpak_even_odd_order_bucket_arrangement_20261209.md#1-the-odd-panel-determines-the-even-panel-but-keep-the-arrangement)
then recovers the entire induced Hamilton-count array up to
the proved module-reversal equivalence. This repairs exactly
the old blind spot: e.g. the [score-identical 11/13 pair](prescribed_start_primegame_f1_20261203/F1.md)
has identical polynomials in every rank and can have different
support-marked triangle defects. No efficient algorithm for
Hamilton path counting follows from that quotient.

## 5. Scope of the analogy

* The cube story's constructive step is real here: ranks give
  the candidate, one graph-matrix verification settles whether
  it exists, and exchanges give shortest moves. On a missing
  triangle we produce a literal counterwitness, not an
  unsuccessful timeout.
* There is a true localized two-factor intersection object
  supporting a primitive lattice, and a global enumerative
  positive polynomial. The open next step inside tournaments
  is to glue the local primitive objects across the higher
  marked strata while retaining compositions and the
  cross-ratio register. The separate
  [matrix correspondence surface](tournament_f1_correspondence_surface_20261209.md)
  already has composition, but not a natural norm relation
  for arbitrary arithmetic operators.
* [Weil's actual curve argument](https://www.jmilne.org/math/xnotes/pRH.pdf)
  needs the action of the *correct* Frobenius and its relation
  to point counts globally. The construction above has no
  surface \(\operatorname{Spec}\mathbb Z\times_{\mathbb F_1}
  \operatorname{Spec}\mathbb Z\), no arithmetic trace formula,
  and no transfer of its local Hodge pairing to the zeta
  function. Neither compactness alone nor this specialized
  rank algorithm proves any generic SAT complexity assertion.

## 6. Binary-field finite receipts

Through five vertices, generate every labelled tournament, and
every binary-field plane by reduced row echelon form. For every
plane, scan all bases directly and check that the rank signature
gives the unique eligible candidate whenever one exists. Also
count \(\sum_S2^{e_T(S)}\) and compare with the direct scan for
each tournament and rank. The aggregate numbers of missing
pairs \((T,W)\), reading ranks in order, are
\[
\begin{array}{c|l}
n=2 & 0\\
n=3 & 2,\ 2\\
n=4 & 96,\ 296,\ 96\\
n=5 & 5824,\ 42080,\ 42080,\ 5824.
\end{array}
\]
The smallest candidate that is already a basis yet fails its
entry check is the four-site binary rank-two example above.
This is an exhaustive finite control, not an audit of the
inherited tournament inventories. Replay with Node.js:

~~~js
function census(n) {
 const V=(1<<n)-1;
 function rk(vs,k){
   const b=new Int32Array(k);
   let r=0;
   for(let v of vs){for(let x=k-1;x>=0&&v;x--)if(v>>x&1){if(b[x])v^=b[x];else{b[x]=v;r++;break;}}}
   return r;
 }
 const pop=Array.from({length:V+1},(_,i)=>i.toString(2).replaceAll("0","").length);
 function grp(k){
  const rows=[];
  for(let p=0;p<=V;p++)if(pop[p]===k){
   const v=Array(n).fill(0), fre=[];let b=0;
   for(let i=0;i<n;i++)if(p>>i&1){v[i]=1<<b;b++;}else for(let j=0;j<b;j++)fre.push([i,j]);
   for(let w=0;w<(1<<fre.length);w++){
    const a=[...v];for(let i=0;i<fre.length;i++)if(w>>i&1){const[j,b]=fre[i];a[j]|=1<<b;}
    const r=pop.map((_,s)=>rk(a.filter((_,j)=>s>>j&1),k));
    rows.push([a,r]);
   }
  }
  return rows;
 }
 const G=Array.from({length:n},(_,k)=>k===0?[]:grp(k)), result=[];
 const E=n*(n-1)/2;
 for(let k=1;k<n;k++){let missed=0, all=0, bad=null, basisHistogram=new Map();
  for(let mask=0;mask<(1<<E);mask++){let deg=new Int32Array(n),incoming=new Int32Array(n);let d=0;
   for(let u=0;u<n;u++)for(let v=u+1;v<n;v++,d++){let a=u,b=v;if(mask>>d&1){a=v;b=u;}deg[a]++;incoming[b]|=1<<a;}
   let chartCount=0;for(let s=0;s<=V;s++)if(pop[s]===k)chartCount+=2**(deg.reduce((f,x,j)=>f+((s>>j&1)*x),0)-k*(k-1)/2);
   let actual=0;
   for(const [a,r] of G[k]){
    let src=[];
    for(let s=0;s<=V;s++)if(pop[s]===k&&r[s]===k){
     let ok=true;
     for(let i=0;i<n&&ok;i++)if(s>>i&1)for(let j=0;j<n;j++)if(!(s>>j&1)&&(incoming[i]>>j&1)&&r[(s^(1<<i))|(1<<j)]===k){ok=false;break;}
     if(ok)src.push(s);
    }
    if(src.length>1)throw Error("overlap");
    let B=0;
    for(let j=0;j<n;j++)if(r[incoming[j]]!==r[incoming[j]|(1<<j)])B|=1<<j;
    if(src.length&&src[0]!==B)throw Error("bad signature");
    if(!src.length&&pop[B]===k&&r[B]===k&&!bad)bad={mask,columns:a,B};
    if(src.length)actual++;else missed++;
    all++;
   }
   if(chartCount!==actual)throw Error("bad count");
  }
  result.push({n,k,planes:G[k].length,all,missed, bad});
 }
 return result;
}
for(let n=2;n<=5;n++)console.log(census(n));
~~~
