# Two vertex rotations cannot lower the improved Rule 30 cone genus

2026-12-11 · ramanujan · PROVED for this specific embedding, not a lower
bound over all embeddings.

[Fermat proved one-vertex stability](fermat_rule30_cone_boundary_faces_single_vertex_stability_20261211.md)
of the [second rectangular cone rotation](tournament_dictionary_rule30_cone_genus_negative_linear_boundary_20261211.md),
which has genus \(\lfloor(T-1)^2/4\rfloor\). In fact no change at **two**
vertices can lower that genus, even if the vertices are arbitrarily
far apart or their cyclic orders are changed simultaneously. The
obstruction is an orientation of three corner slots, not a count of
how many periodic tiles were tested.

## First-return reduction

Let A,B be the changed vertices; it suffices to consider distinct
vertices. At a vertex, its rotation permutes its outgoing darts in
one cycle. A change of cyclic order acts on face successors by
postcomposing with \(\pi_A=\rho_A'\rho_A^{-1}\) at A and
\(\pi_B=\rho_B'\rho_B^{-1}\) at B. Both permutations are even.
Retain only outgoing darts at the two target vertices and compress every
old face that visits them to its first-return cycle on those darts.
Call the resulting permutation R. The new return permutation is
\((\pi_A\sqcup\pi_B)R\); all faces missing the changed vertices are
irrelevant.

Write n for the number of retained darts and b for the number of
A-to-B transitions of R. Postcomposition cannot change b, and there
are equally many transitions B-to-A. A new cycle with such transitions
uses at least two darts per A-to-B transition, so the number of new
cycles is at most n−b. Write \(r_A,r_B\) for the excess of local darts
over distinct faces seen at A,B respectively. On an old return cycle
using a darts at A and c at B, its contribution to
\(n-b-\#\text{old cycles}\) is at most
\((a-1)_++(c-1)_+\): if it meets both vertices it has at least one
A-to-B transition; otherwise the bound is equality. Summing gives
\[
 \#\text{new faces}-\#\text{old faces}\le r_A+r_B.
\]
Face-number change is even. Since the explicit boundary walks give
\(r_A,r_B\le1\), a gain is possible only when both equal one and the
upper cycle bound n−b is attained. If the vertices share no old face,
their changes act on disjoint sets of faces, and the one-vertex
bound already prevents any gain.

## Where the two repetitions can live

The only repeated visits in the face list are on the single residual
boundary face and the terminal hexagon on the opposite slope.
On the long face the repeated vertices are \((\epsilon j,j)\),
\(1\le j<T\), with \(\epsilon=1\) for even T and −1 for odd T;
when T is odd the root repeats too. The terminal hexagon repeats
\((-\epsilon(T-1),T-1)\). This follows directly from the explicit
residual and hexagon words in the [exact rotation proof](tournament_dictionary_rule30_cone_genus_negative_linear_boundary_20261211.md).
For \(T\ge4\), that exceptional terminal-hexagon vertex shares no face
with a repeated vertex on the residual face. In fact their horizontal
gap is at least three, excluding quadrilaterals, and all the certified
hexagons lie on the terminal-hexagon side and miss the repeated residual
vertices. The residual face itself misses the exceptional vertex.

Thus both changed vertices must be on the repeated slope of the residual
face. The old mixed face on their four repeated darts is
\[
                      (a_0\,a_1\,b_0\,b_1),
\]
using A for the smaller time index; \(a_0\) leaves the smaller vertex on
the descending visit, and \(a_1\) on the ascending visit. If the two
vertices are two time steps apart, the only two-edge route between
them is along the slope, so no quadrilateral contains both. If farther
apart, no quadrilateral can contain both either. If adjacent on the slope,
a shared quadrilateral must use their common edge (time parity differs).
One side of that edge already belongs to the residual face, so there
can be at most one shared quadrilateral. Thus besides singleton cycles
the return permutation has just the four-cycle above, or that four-cycle
and a two-cycle \((a_2\,b_2)\).

## The forbidden local orientation

To attain all n−b new cycles, every same-vertex transition must become
a singleton cycle, and each mixed transition must be paired into a
two-cycle. In particular \(\pi_A(a_1)=a_0\).
If there is no extra shared quadrilateral, all other retained A darts
outside \(\{a_0,a_1\}\) must be fixed by \(\pi_A\). This forces the odd
transposition, a contradiction.

If there is an extra quadrilateral, all retained A darts outside
\(\{a_0,a_1,a_2\}\) must still be fixed; evenness now forces
\(\pi_A=(a_1\,a_0\,a_2)\). But this is the **inverse** of the cyclic
ordering of the same three darts in \(\rho_A\).
To check it in the native labels, let the smaller slope index be j.
The reverse slope edge lies in a separate quadrilateral exactly when
\(j\equiv T\pmod2\), by the local successor at A. For even T that
quadrilateral starts at (j,j) with dart word 0235; then
\((a_0,a_1,a_2)=(5,2,0)\) in cyclic order. For odd T it starts at
(−j,j) with dart word 2053, giving \((3,0,2)\) in cyclic order.
At the other parity both slope-edge sides lie in the residual face.
Postcomposing a cyclic order by the inverse three-cycle on those
three marked darts splits it into three cycles: after suppressing
unmarked positions the two three-cycles cancel. Thus \(\pi_A\rho_A\)
is not a cyclic order, a contradiction. The two small depths
T=2,3 are checked by the exhaustive return-permutation test below.

The replay checks 240 distinct first-return types over depths 2–24
and tries all local cyclic orders for each type, with no two-vertex
improvement. The classification above, not stabilization of that finite
list, proves the result at arbitrary depth. Coordinated changes at
three or more vertices and the global minimum genus remain open here.

~~~js
const D=[[-1,1],[0,1],[1,1],[1,-1],[0,-1],[-1,-1]], R="123450/501234/140253/241530".split("/").map(x=>[...x].map(Number));
const C={};
function perms(n){
 if(C[n])return C[n];
 const L=[];function rec(w,t){if(!t.length){const p=[];w.forEach((x,i)=>p[x]=w[(i+1)%n]);L.push(p);return;}for(const x of t)rec(w.concat(x),t.filter(y=>y!==x));}
 rec([0],Array.from({length:n-1},(_,i)=>i+1));return C[n]=L;
}
function cy(p){let s=0,c=0;for(let i=0;i<p.length;i++)if(!(s>>i&1)){c++;let j=i;do{s|=1<<j;j=p[j];}while(!(s>>j&1));}return c;}
function build(T){
 const ok=(x,t)=>t>=0&&t<=T&&Math.abs(x)<=t, h=T%2?0:2,V=[],F=[],I=[],id=(x,t)=>t*t+t+x;
 for(let t=0;t<=T;t++)for(let x=-t;x<=t;x++){
  const dirs=D.map(([u,v],i)=>ok(x+u,t+v)?i:-1).filter(j=>j>=0),orig=dirs.map(d=>{let r=R[((x&1)+2*(t&1))^h][d];while(!dirs.includes(r))r=R[((x&1)+2*(t&1))^h][r];return dirs.indexOf(r);});
  const mod=perms(dirs.length).map(p=>{let w=[];orig.forEach((d,i)=>w[d]=p[i]);return [w,p]});
  V.push({x,t,dirs,orig,mod,faces:new Set()});
 }
 let face=0;
 for(let i=0;i<V.length;i++)for(let b=0;b<V[i].dirs.length;b++){
  if(F[6*i+b]!==undefined)continue;let j=i,k=b,s=0;
  while(F[6*j+k]===undefined){const u=V[j],d=u.dirs[k];
   F[6*j+k]=face;I[6*j+k]=s++;u.faces.add(face);
   j=id(u.x+D[d][0],u.t+D[d][1]);k=V[j].orig[V[j].dirs.indexOf((d+3)%6)];}
  face++;
 }
 return {V,F,I,face};
}
const memo=new Map();
function best(T){
 const {V,F,I}=build(T);
 let types=0;for(let u=0;u<V.length;u++)for(let v=u+1;v<V.length;v++){
  const A=V[u],B=V[v];if(A.dirs.length<=2||B.dirs.length<=2||![...A.faces].some(f=>B.faces.has(f)))continue;
  const ds=A.dirs.map((_,j)=>6*u+j).concat(B.dirs.map((_,j)=>6*v+j)),g=ds.map((_,j)=>j),ret=[];
  g.sort((a,b)=>F[ds[a]]-F[ds[b]]||I[ds[a]]-I[ds[b]]);
  for(let i=0;i<g.length;){let j=i+1;while(j<g.length&&F[ds[g[j]]]===F[ds[g[i]]])j++;
   for(let k=i;k<j;k++)ret[g[k]]=g[k+1<j?k+1:i];i=j;}
  const key=[A.orig.join(""),B.orig.join(""),ret.join(",")].join("/");
  let win=memo.get(key);
  if(win===undefined){
   const before=cy(ret);win=null;types++;
   for(const [a0,a1] of A.mod)for(const [b0,b1] of B.mod){
    const perm=a0.concat(b0.map(x=>x+a0.length));if(cy(ret.map(x=>perm[x]))>=before+2){win=[a1,b1];break;}
   }memo.set(key,win);
  }
  if(win){
   const encode=(p,Q)=>{let v=[],j=0;do{v.push(Q.dirs[j]);j=p[j];}while(j!==0);return v.join("");};
   return {T,types,win:[[A.x,A.t,encode(win[0],A)],[B.x,B.t,encode(win[1],B)]]};
  }
 }
 return {T,types,win:null};
}
let tot=0;
for(let t=2;t<=24;t++){const r=best(t);if(r.win)throw Error(JSON.stringify(r));tot+=r.types;}
if(tot!==240)throw Error(tot);
console.log({depths:23,types:tot});
~~~
