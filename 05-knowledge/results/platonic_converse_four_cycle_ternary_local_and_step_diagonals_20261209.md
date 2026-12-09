# The five Platonic states on one pinned tournament frame

**PROVED:** a literal quarter-turn on a five-board register whose
square is tournament converse; the minimal order for five distinct
ordinary classes in this converse pattern; exact local solid-number
budgets at both 3 and 2, with a complete ternary row decoder; and
a general step-\(d\) quartic diagonal and a bounded consecutive-block
obstruction for higher powers. **FINITE-EXACT:** small tournament
class enumeration, and a nonconsecutive four-versus-three
fourth-power witness. No pure global Pollock conjecture is deduced
from local coverage.

This extends the [geometric sign map](three_to_five_duality_berggren_platonic_petersen_faces_20261208.md),
[the four-vertex deletion, on presentations](four_vertex_3_to_5_graded_tetrahedron_20261208/README.md),
[the Moore affine five-point chart and four Platonic trades](paley_3_27_moore_edge_grid_platonic_trade_lattice_20261209.md),
[the count-versus-arrangement atlas](chanpak_even_odd_order_bucket_arrangement_20261209.md),
and the [polygonal Pascal two-slope formula](polygonal_pascal_two_level_pairs_quartic_prime_sign_20261208.md).
The attached step-one/step-two arrays are used as design input;
unchecked numerical identities in them are not used as lemmas.
A related older [packet on the Platonic local budgets](../../agents/broadcast/MSG-1499-from-klein-2026-06-30-klein-s57-platonic-solids--p.md)
has priority for the numerical ternary list. The explicit address
rules, the mixed/local refinements, and the finite-to-geometric
transport are the focus here.

## 1. One fixed state and two actual converse pairs

Pin \(0\to1\to2\to3\to4\) and initially orient every other
comparison forward. Retain just three configurable backwards
chords, with bits \(a,b,c\) on \(02,24,13\) respectively.
Use the five actual presentations \(000\) and the four
with \(a+b=1\) over the integers. They give five distinct
ordinary tournament classes:

| Original flat symbol | Spherical symbol | Solid | Backward chords | \(H\) |
|---|---|---|---|---:|
| \(\{4,4\}\) | \(\{3,3\}\) | tetrahedron | none | 1 |
| \(\{3,6\}\) | \(\{3,4\}\) | octahedron | \(02\) | 3 |
| \(\{3,6\}\) | \(\{3,5\}\) | icosahedron | \(02,13\) | 5 |
| \(\{6,3\}\) | \(\{4,3\}\) | cube | \(24\) | 3 |
| \(\{6,3\}\) | \(\{5,3\}\) | dodecahedron | \(24,13\) | 5 |

With one short chord the only nontrivial strong component
is a triangle at the start or end of the strong-component
order. With both displayed chords it is a strong order-four
tournament at the start or end, hence gives five Hamilton
paths. The center is transitive. This proves the five
ordinary classes are distinct and classifies their two
converse pairs by the nontrivial component's size and
position. The particular fixed-spine masks in lexicographic
pair order \(01,02,\ldots,34\), bit 1 backwards, are
\(0,2,34,256,288\).

Normalized converse reverses labels and all arrows, hence
\(D(a,b,c)=(b,a,c)\). It fixes the center and crosses each
arm at fixed \(c\). The single actual edit \(c\mapsto c+1\)
(working in \(\mathbb F_2\)) changes the cap at fixed arm
and commutes with \(D\) on the four noncentral boards.
There is a uniform gate on the full pinned cube, with all
other chords held:
\[
  s=a+b,\qquad Q(a,b,c)=(a+sc,\ b+sc,\ c+s)
                  \quad\text{over }\mathbb F_2 .
\]
It fixes every \(s=0\) input, in particular the actual
\(000\) board. On the four selected \(s=1\) states it
is an order-four permutation with \(Q^2=D\). One traversal
is octahedron \(\to\) icosahedron \(\to\) cube \(\to\)
dodecahedron \(\to\) octahedron. It alternates flipping
one comparison and flipping three. It is not an
undocumented single-arc four-cycle: the induced class
single-arc graph on the four asymmetric order-five classes
is exactly two disjoint edges. The normalized converse
itself changes the two bits \(02,24\) on this orbit.
The full enumeration also verifies that all four asymmetric
order-five classes appear here; order four has only one
asymmetric pair and smaller orders have none.
Thus this is minimal **as five ordinary classes**, unlike
the inherited five presentations of one four-vertex class.


### A linear quarter-converse on the entire six-chord cube

The selected five states do not even require a nonlinear
gate. On their three chosen coordinates define
\[
 R(a,b,c)=(a+c,\ b+c,\ c+a+b)\quad\text{in }\mathbb F_2.
\]
Write \(R=I+N\). Then \(N^3=0\), \(N^2(a,b,c)=(a+b,a+b,0)\),
and \(R^2(a,b,c)=(b,a,c)\) at **every** input. This linear
version agrees with \(Q\) on the selected four-state orbit
and fixes the selected center. Unlike the masked gate \(Q\),
it need not fix every off-register input with \(a=b\).

On the other three free chords apply another copy:
\((03,14,04)\) is a reflection pair with a fixed chord,
just as \((02,24,13)\) is. Their direct sum is an exact
linear square root of **all** normalized converse on the
six-bit fixed-spine cube. There are four fixed presentations,
six 2-cycles, and twelve 4-cycles (a single block has
two fixed presentations, one 2-cycle, one 4-cycle; the
full cube has 16 points fixed by the square).
This identifies a literal four-step circuit behind
the selected five-state geometry. It does *not* induce
a permutation of the complete isoclass metagraph:
pinned masks 4 and 6 are isomorphic, but the full root
sends them to masks 12 and 46, whose canonical masks
are 12 and 10 respectively. The finite scan verifies
these labels. Keeping the rooted comparison frame is
essential outside the five prescribed distinct classes.

### Two different three-element views, both exact


The angle rule is still doing real work. For \(p,q\ge3\),
flat closure \(1/p+1/q=1/2\) gives the three stated symbols;
strict inequality gives the five spherical ones.
Keep \(p=3\) on the triangular arm and \(q=3\) on its
hexagonal converse. Replace the flat parameter 6 by 4
or 5. Decreasing both equal parameters at the square gives
only \((3,3)\). Both arms share that same spherical terminal
if their variable is reduced all the way to 3; it is counted
once. Thus the **ancestor projection** remembers the arm,
forgets the cap, and commutes with planar duality.
The **converse quotient** instead remembers the cap,
forgets the arm, and has a fixed singleton and two fibres
of size two. These are two distinct three-element
quotients of the same five-state board. Equating them
would incorrectly send geometric duals to the same flat
ancestor (triangular and hexagonal are dual to each other).

In fact the solid cap can be **read from the actual path
height**: \(r=(H+5)/2\) gives \(3,4,5\). Read the arm from
whether the unique nontrivial strong component is first or
last. This recovers each ordered Schläfli symbol from
the unlabelled tournament in the five-state register.
Once \(r\) is read, Euler's formula for the \((3,r)\) or
\((r,3)\) sphere gives
\[
 E=(1/3+1/r-1/2)^{-1}=\frac{6r}{6-r},
\]
so the edge counts are \(6,12,30\) on the three folded
classes. The equality case \(r=6\) has zero angular defect,
not a missing finite tournament of \(H=7\).
This is a typed combinatorial and angular transport, not
a geometric deformation of the entire square grid
or a proof of a Hamiltonian-height exclusion.

## 2. Pollock: the same cap data must keep an arithmetic sheet bit

Use shifted tetrahedra \(F(x)=(x^3-x)/6\) and
\(L(n)=\binom n2\). With \(T,C,O,I,D\) denoting
tetrahedra, cubes, octahedra, icosahedra and dodecahedra
in their ordinary indexing,
\[
\begin{array}{c|l}
T(n)&F(n+1)\\
C(n)&6F(n)+n\\
O(n)&4F(n)+n\\
I(n)&15F(n)-5L(n)+n\\
D(n)&27F(n)-9L(n)+n .
\end{array}
\]
Indeed \(3F(n)-L(n)=n^2(n-1)/2\). The triangular shift and
the cubic lift are thus visible separately in the very
same equations. They do not have coinciding local
summand budgets when a converse flag is forgotten.

**Exact ternary lemma, including the inverse charts.**
All assertions below concern positive integer indices
modulo every \(3^k\); computations over \(\mathbb Z_3\)
give them since one can choose a positive representative
with sufficiently many base-three digits.

* On *each* input branch \(x=a+3t\), \(a=0,1,-1\),
  \(F(x)\) is bijective onto \(\mathbb Z_3\): its
  \(t\)-coefficient is \((3a^2-1)/2\), a unit, and
  the higher coefficients are divisible by 3. The
  corresponding coefficients for \(O(a+3t)\) are
  \(6a^2+1,18a,18\). So each of its three branches
  also covers all residues, by successive digit lifting.
  \(D\) itself is the identity modulo 3 and has unit
  derivative, so it is bijective on \(\mathbb Z_3\).
* A cube on \(n=\pm1+3t\) covers the entire \(\pm1+9\mathbb Z_3\)
  by the normalized unit-derivative chart. The third row
  is \(n=3t\), giving \(27t^3\): the pattern repeats.
  For two, three or four cubes the supports are exactly
  the full classes \(-s,\ldots,s\bmod9\) for \(s=2,3,4\).
  Each residue there has a presentation with at least
  one unit slot (use a cancelling \(+1,-1\) pair
  at zero), so it lifts, and the converse follows mod 9.
  The measure of the single-cube image in \(\mathbb Z_3\)
  is \((2/9)\sum_{j\ge0}3^{-3j}=3/13\).
* \(I\) takes only residues 0 and 1 modulo 3.
  On \(n\equiv0,1\pmod3\) its derivative
  \(1+n\bmod3\) is nonzero, and each regular row
  covers its full output class. The remaining
  \(n\equiv2\pmod3\) row is genuinely quadratic:
  there is a unique critical \(\xi\equiv-1\bmod3\)
  because \(I''(\xi)\equiv1\bmod3\). On its coset
  \[
   I(\xi+3t)=I(\xi)+9t^2(A+15t/2),\qquad A=I''(\xi)/2.
  \]
  The unit \(1+(15/2A)t\) is a square in \(1+3\mathbb Z_3\).
  The substitution \(t\mapsto t\sqrt{1+(15/2A)t}\)
  is a bijective unit-derivative chart (choose the
  square root congruent to one). Thus this third row
  is exactly \(I(\xi)+9 A(\mathbb Z_3)^2\). It is not
  another free linear row. Two icosahedra already
  cover all outputs using the first two rows only.

This proves the sharp vector **\(1,4,1,2,1\)**. With
prescribed mixed slots, any \(T,O,D\) slot suffices by
itself with the others fixed. Otherwise two \(I\) slots,
one \(I\) plus one cube, or four cubes suffice.
The one-\(I\)/one-cube case uses the cube to choose
the mod-3 residue and lifts the regular \(I\) row.
These conditions are necessary as well: the remaining
cases are only one \(I\), or up to three pure cubes.
Consequently a folded \((C,O)\) address can have budget
four *or* one, and a folded \((I,D)\) address two *or*
one, on two graph boards with the same \(H\).
The converse flag is essential to the arithmetic
readout even when the angular data and path height agree.

For contrast, at \(2^k\) the sharp pure vector is
**\(1,2,1,1,1\)**. \(F(2t)=(4t^3-t)/3\) and
\(O(t)\) are bijective 2-adic charts. The odd-input
cube map covers all odd values, and a sum of two odd
cubes covers all even values; one cube misses 2 mod 4.
If \(P\) is \(I\) or \(D\), on \(n=2t+1\) its
formula is \(2t+1+A(2t+1)^2t\) with \(A=5\) or 9;
this is an affine permutation mod 2 with odd
derivative. This supplies a single 2-adic row for
every target even though a 3-adic row might be missing.
CRT then gives the same sharp vector as at 3 for simultaneous
coverage modulo all \(2^a3^b\), by matching local indices
slot by slot (pad unused slots by local zeros).
This is local coverage, not positivity at arbitrary
absolute heights.

## 3. The attached step-one and step-two arrays are two cases of one diagonal

Take the inherited two-variable count \(G(x,y)\) for
the two-level polygonal board, and specialize \(x=z,y=z^d\).
The resulting series is
\[
 G_d(z)=\frac1{(1-z)(1-z^d)^2}
       +\frac{z^{d+1}}{(1-z)^2(1-z^d)^3}.
\]
For \(L=dq+r\), \(0\le r<d\), its **exact** coefficient is
\[
 [z^L]G_d
   =\binom{q+2}{2}+r\binom{q+2}{3}+d\binom{q+2}{4}.        \tag{3}
\]
For the first summand, sum \(j+1\) over \(0\le j\le q\).
For the second, the coefficient is
\(\sum_{j=0}^{q-1}[d(q-1-j)+r]\binom{j+2}{2}\),
allowing the last zero at \(r=0\); hockey-stick sums give (3).
At \(d=1\) this is the supplied [A055795](https://oeis.org/A055795)
with argument \(q+2\), and at \(d=2\) it gives exactly
the attached parity-split list. The general \(d\) is
a defined interpolation on the same two-level inventory,
not a claim that scaling a power identity by \(d\)
forces this new counting problem.

There is a real **ternary** counterpart \(d=3\):
its three rank-\(q\) reads have common quadratic and
quartic parts and successive differences
\(\binom{q+2}{3}=T(q)\). More generally each block of
\(d\) increments has \(d-1\) steps of size \(T(q)\)
and one boundary step \(T(q)+q+2\).
Thus the blocked polygonal/simplicial diagonal records
one explicit boundary carry rather than confusing the
even and odd formulas with the balance pivot itself.

## 4. Consecutive-power balance imposes a different, sharp restriction

Let \(s\ge1\) be the number of terms on the shorter side
and \(d>0\) the step. Divide out \(d^k\), put \(x=m/d\)
and \(N=s(s+1)\). The consecutive equal-count problem
from the attachment becomes the *one equation*
\[
 x^k+\sum_{j=1}^{s}(x-j)^k=\sum_{j=1}^{s}(x+j)^k .
\]
For \(k=1,2\), the positive pivots are exactly \(N,2N\).
For every integer \(k\ge3\) the positive real pivot is unique:
after dividing by \(x^{k-1}\), the equation is
\[
  x=kN+
       2\sum_{\substack{\ell\ge3\\\ell\text{ odd}}}
           \binom{k}{\ell}\frac{\sum_{j=1}^s j^\ell}{x^{\ell-1}} .
\]
The right side is decreasing and the left is increasing.
Any rational pivot must be an **even integer**:
the original polynomial is monic integral and reduces
to \(x^k\) mod 2. Write \(\delta=x-kN>0\) and
\[
          \delta_0=\frac{(k-1)(k-2)}{12k}.
\]
Using \(\sum j^3=N^2/4\), the leading term of \(\delta\)
is \(\delta_0(kN/x)^2\). Consecutive odd tail terms have
ratio at most \(1/[20(s+1)^2]\): their power-sum
ratio is \(\le s^2\), and the binomial ratio is
\(\le k^2/[(\ell+1)(\ell+2)]\). Therefore
\[
 \delta_0(1+\delta/(kN))^{-2}\le\delta
             \le\frac{\delta_0}{1-1/[20(s+1)^2]} .
\]
For \(3\le k\le26\) the upper bound is \(<2\);
both \(kN\) and an integer pivot would be even, so
no positive rational pivot exists at **any** \(s\).
For every \(k\ge3\), the same inequalities give
\(\delta-\delta_0\le\delta_0/[20(s+1)^2-1]\) and
\(\delta_0-\delta\le2\delta_0\delta/(kN)< k/(70N)\).
If \(s\ge k\), both bounds are \(<1/(12k)\).
But \(\delta_0\) is nonintegral for \(k\ge3\) because
its numerator is 2 modulo \(k\); its distance from
an integer is at least \(1/(12k)\). This rules out
rational pivots for \(s\ge k\) at **every** exponent.
It does not rule out all \(s<k\) at higher exponents,
nor does it follow just from counting variables.

The nonconsecutive four-versus-three problem is different:
\[
                 2^4+3^4+5^4+12^4=4^4+9^4+11^4=21458.
\]
All seven bases are distinct and the gcd is 1.
Finite enumeration through 12 makes 12 the first possible
maximum in this seven-distinct-base scope. This replaces
the speculative quartic numerical matches in the attachment
without making a claim about all unrestricted power-sum
families.

## Replay

The tournament replay canonicalizes every labelled mask
through order five up to the supplied permutations and
enumerates its one-arc neighbors. The quartic replay
below only checks the declared scope (all seven distinct).
The local prime-power and consecutive-block results above
have independent all-depth proofs.

~~~js
function charts(n) {
 const pairs=Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>[i,i+1+j])).flat(), m=pairs.length,V=(1<<m)-1;
 const id=Array.from({length:n},()=>Array(n).fill(-1));pairs.forEach(([i,j],t)=>id[i][j]=id[j][i]=t);
 function perms(a){if(!a.length)return [[]];return a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(w=>[x,...w]));}
 const pp=perms([...Array(n)].map((_,i)=>i)).map(p=>pairs.map(([i,j])=>[1<<id[p[i]][p[j]],p[i]>p[j]]));
 function ca(w){let x=V;for(let p of pp){let s=0;for(let j=0;j<m;j++)if(Boolean(w&p[j][0])!==p[j][1])s|=1<<j;x=Math.min(s,x);}return x;}
 let C=Array.from({length:V+1},(_,i)=>ca(i)),non=[...new Set(C)].filter(x=>C[x^V]!==x);
 let f={}; for(let w=0;w<=V;w++)if(non.includes(C[w]))for(let j=0;j<m;j++)for(let k=j+1;k<m;k++){
 const F=[w,w^(1<<j),w^(1<<j)^(1<<k),w^(1<<k)],d=F.map(x=>C[x]);
 if(new Set(d).size===4&&d.every(x=>non.includes(x))&&C[F[0]^V]===d[2]&&C[F[1]^V]===d[3]){
   const key=String([...d].sort((x,y)=>x-y));
   if(!f[key])f[key]={F,d,bits:[j,k],pairs:[pairs[j],pairs[k]]};
 }}
 function adj(x,y){for(let w=0;w<=V;w++)if(C[w]===x)for(let j=0;j<m;j++)if(C[w^(1<<j)]===y)return true;return false;}
 const g=non.map(x=>[x,C[x^V],non.filter(y=>x!==y&&adj(x,y))]);
 const height=w=>{let ct=0;for(let p of perms([...Array(n)].map((_,i)=>i)))if(p.slice(1).every((v,i)=>Boolean(w&(1<<id[p[i]][v]))===(p[i]>v)))ct++;return ct;};
 const first=Object.values(f)[0];
 let centers=first?[...new Set(C)].filter(x=>C[x^V]===x).map(x=>[x,height(x),first.d.filter(y=>adj(x,y))]):[];
 const refl=w=>pairs.reduce((a,[i,j],t)=>a+((w>>id[n-1-j][n-1-i]&1)<<t),0);
 const pinned=w=>!pairs.some(([i,j],t)=>j===i+1&&(w>>t&1));
 const hits=[], sk=[];
 for(let w=0;w<=V;w++)if(pinned(w))for(let e=0;e<m;e++){const [i,j]=pairs[e];if(j===i+1||i+j!==n-1)continue;
 const v=w^(1<<e); if(C[w]===2&&C[v]===4)hits.push({w,v,r:refl(w),s:refl(v),e,pair:pairs[e]});
 if(w===refl(w)&&C[v]===C[w])sk.push({w,v,cl:C[w],h:height(w),pair:pairs[e]});}
 const inv=w=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i!==j&&(Boolean(w>>id[i][j]&1)===(i>j))?1<<j:0).reduce((x,y)=>x+y,0));
 return {hits,sk,h:non.map(x=>[x,height(x)]),centers:[...new Set(C)].filter(x=>C[x^V]===x).map(x=>[x,height(x),non.filter(y=>adj(x,y))]),pins:[...new Set(C.filter((_,i)=>pinned(i)))],rows:hits[0]?[hits[0].w,hits[0].v,hits[0].r,hits[0].s].map(inv):[]};
}
console.log([3,4,5].map(charts));
function linearCharts(n) {
 const pairs=Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>[i,i+1+j])).flat(), m=pairs.length,V=(1<<m)-1;
 const id=Array.from({length:n},()=>Array(n).fill(-1));pairs.forEach(([i,j],t)=>id[i][j]=id[j][i]=t);
 function perms(a){if(!a.length)return [[]];return a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(w=>[x,...w]));}
 const pp=perms([...Array(n)].map((_,i)=>i)).map(p=>pairs.map(([i,j])=>[1<<id[p[i]][p[j]],p[i]>p[j]]));
 function ca(w){let x=V;for(let p of pp){let s=0;for(let j=0;j<m;j++)if(Boolean(w&p[j][0])!==p[j][1])s|=1<<j;x=Math.min(s,x);}return x;}
 let C=Array.from({length:V+1},(_,i)=>ca(i)),non=[...new Set(C)].filter(x=>C[x^V]!==x);
 let f={}; for(let w=0;w<=V;w++)if(non.includes(C[w]))for(let j=0;j<m;j++)for(let k=j+1;k<m;k++){
 const F=[w,w^(1<<j),w^(1<<j)^(1<<k),w^(1<<k)],d=F.map(x=>C[x]);
 if(new Set(d).size===4&&d.every(x=>non.includes(x))&&C[F[0]^V]===d[2]&&C[F[1]^V]===d[3]){
   const key=String([...d].sort((x,y)=>x-y));
   if(!f[key])f[key]={F,d,bits:[j,k],pairs:[pairs[j],pairs[k]]};
 }}
 function adj(x,y){for(let w=0;w<=V;w++)if(C[w]===x)for(let j=0;j<m;j++)if(C[w^(1<<j)]===y)return true;return false;}
 const g=non.map(x=>[x,C[x^V],non.filter(y=>x!==y&&adj(x,y))]);
 const height=w=>{let ct=0;for(let p of perms([...Array(n)].map((_,i)=>i)))if(p.slice(1).every((v,i)=>Boolean(w&(1<<id[p[i]][v]))===(p[i]>v)))ct++;return ct;};
 const first=Object.values(f)[0];
 let centers=first?[...new Set(C)].filter(x=>C[x^V]===x).map(x=>[x,height(x),first.d.filter(y=>adj(x,y))]):[];
 function linear(w){
 const r=(w,a,b,c)=>{
  const x=w>>a&1,y=w>>b&1,z=w>>c&1;
  return w^(z<<a)^(z<<b)^((x^y)<<c);
 };
 return r(r(w,1,8,5),2,6,3);
}
const pinned=w=>!pairs.some(([i,j],t)=>j===i+1&&(w>>t&1));
const own=new Map(),shist={};let hit=null;
for(let w=0;w<=V;w++)if(pinned(w)){
 let x=linear(w),k=1;while(x!==w){x=linear(x);k++;}
 shist[k]=(shist[k]??0)+1;
 let c=C[w],v=C[linear(w)],rec=own.get(c);
 if(rec&&rec[1]!==v&&!hit)hit=[rec,[w,v],c,linear(rec[0]),linear(w)];
 if(!rec)own.set(c,[w,v]);
}
return {shist,hit};
}
console.log(linearCharts(5));
const p4 = x => x**4;
let witnesses=[];
for(let a=1;a<=12;a++)for(let b=a+1;b<=12;b++)
for(let c=b+1;c<=12;c++)for(let d=c+1;d<=12;d++)
for(let e=1;e<=12;e++)for(let f=e+1;f<=12;f++)
for(let g=f+1;g<=12;g++){
 const l=[a,b,c,d],r=[e,f,g];
 if(r.some(x=>l.includes(x)))continue;
 if(l.map(p4).reduce((x,y)=>x+y)===r.map(p4).reduce((x,y)=>x+y))
    witnesses.push({l,r,max:Math.max(d,g)});
}
console.log(witnesses);
~~~
