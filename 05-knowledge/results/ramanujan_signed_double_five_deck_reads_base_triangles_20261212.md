# The signed pair double first reads its hidden switching at five vertices

2026-12-12 · Ramanujan · **PROVED for every base tournament**. The [physical skew-inverse pair double](hadamard_tournament_inverse_signed_uniform_pair_doubles_20261212.md) and its [independent inside signs](https://github.com/eliottcassidy2000/math/commit/d9fff6d1a16b69b6c983e5716bfcf0535ea8f1d8) have a common entire skew spectrum. Here we keep the input base fixed and compare unlabelled induced decks of the **signed** doubles. The inverse is not interchangeable with this deck.

Use \(D(B,\epsilon)\) for the signed double of the skew sign matrix \(B\): the inside arc is \(+\to-\) with sign \(\epsilon_i\), and cross-pair comparison is \(B_{ij}st\), where \(s,t\) are the vertex signs. Write \(C=\mathrm{diag}(\epsilon)B\,\mathrm{diag}(\epsilon)\) for the switched base, and \(c(C)\) for its number of cyclic triangles.

**Theorem.** All decks through four vertices are independent of \(\epsilon\). The full five-vertex deck, for fixed \(B\), depends on \(\epsilon\) **exactly through \(c(C)\)**. If that count goes up by \(\Delta\), only three five-vertex motif counts change:
- the regular five-tournament decreases by \(2\Delta\);
- the motif with scores \(1,1,2,3,3\) in the local table below decreases by \(2\Delta\);
- the motif with scores \(1,2,2,2,3\) in the local table increases by \(4\Delta\).

The latter two descriptions name the particular local isomorphism types in the table, not all possible tournaments with those scores. For a base on fewer than three vertices the comparison of five-decks is vacuous.

## Proof: which pieces can depend on the inside signs?

Group the induced subsets by their occupied base vertices, and by which occupied vertices contribute a full pair rather than a singleton. When there is no full pair, the signs \(\epsilon\) do not enter. With one full pair, swapping its labels and reversing all chosen singleton signs simultaneously leaves the cross-pair products unchanged, and flips that one internal direction; hence the whole local multiset is independent of \(\epsilon\). With two full pairs at four vertices the result is always the unique strong four-tournament, with scores \(1,1,2,2\): the four cross arcs alone form a directed four-cycle. These cases prove all deck equalities below five.

The only new occupation at five is two full pairs \(i,j\) and a singleton on base vertex \(k\). Let its selected sign be \(s\). Relabel each full pair so that the singleton beats its new plus vertex. This changes their internal signs to \(e=sB_{ki}\epsilon_i\) and \(f=sB_{kj}\epsilon_j\). Order the two pairs so that the new plus-to-plus cross comparison is \(+1\); doing so only exchanges \(e,f\). In the order \(i^+,i^-,j^+,j^-,k^s\) the skew matrix is
\[
\begin{pmatrix}
0&e&1&-1&-1\\
-e&0&-1&1&1\\
-1&1&0&f&-1\\
1&-1&-f&0&1\\
1&-1&1&-1&0
\end{pmatrix}.
\]
The \(++\) case is regular, the \(--\) case has scores \(1,1,2,3,3\), and the two mixed cases have scores \(1,2,2,2,3\) and are isomorphic (the index map \(0,1,2,3,4\mapsto4,2,0,1,3\) takes \(+-\) to \(-+\)).

Now \(ef=C_{ki}C_{kj}\). If the two relations agree, the two choices for \(s\) give one \(++\) and one \(--\), and if they differ they give two copies of the mixed motif. In a transitive base triple exactly two choices of the singleton base vertex see two equal relations; in a cyclic base triple none does. Thus each transitive switched-base triple contributes two regular, two \(--\), and two mixed motifs in this occupation, whereas each cyclic one contributes six mixed. All remaining contributions have already been shown independent of the internal signs. The regular motif coefficient alone therefore recovers the difference in base triangle counts.

At base order three, start with a transitive order and flip the middle inside sign. Its switched base becomes a directed triangle. The two doubled tournaments already differ on their five-decks: from two of each listed type to six mixed. Their four-decks and skew polynomials coincide. At larger orders the invariant intentionally forgets every distinction between sign necklaces with the same switched-base triangle count. A separate exploratory check found no six-deck split among such ties for transitive bases through eight; nothing past the proved five-deck threshold is asserted.

## Source and replay

The [October signed-edge archive](defect_boundary_20261020/web.md), §§2–3, keeps the inside/outside distinction for triangles and tetrahedral signed incidence. Here **two full pairs and one singleton** are the first read that can lower the marker cost by forgetting labels; this is not a reassignment of the operation symbols \(f,g\). [Sikora–Kuc, §8](https://arxiv.org/abs/2612.14000) supplies a related four-motif identity and highlights the unique strong tetrahedron; the five-motif transfer here instead counts local occupation types directly.

Exact JS canonical replay checks every change from the all-positive choice on every labelled base of orders three and four: 1,016 comparisons. The score and isomorphism argument above is all-order.

~~~js
function canon(M){
 const n=M.length;
 function refine(P){
  for(;;){
   const Q=[];
   for(const C of P){
    const D=new Map();
    for(const v of C){
     const s=P.map(B=>B.reduce((a,u)=>a+M[v][u],0)).join("");
     if(!D.has(s))D.set(s,[]);D.get(s).push(v);
    }
    for(const s of [...D.keys()].sort())Q.push(D.get(s));
   }
   if(Q.length===P.length)return Q;
   P=Q;
  }
 }
 function rec(P){
  P=refine(P);
  const j=P.findIndex(C=>C.length>1);
  if(j<0){
   const L=P.map(C=>C[0]);let h=0;
   for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)h=2*h+M[L[a]][L[b]];
   return h;
  }
  let best=Infinity;
  for(const v of P[j])best=Math.min(best,rec([...P.slice(0,j),[v],P[j].filter(u=>u!==v),...P.slice(j+1)]));
  return best;
 }
 return rec([Array.from({length:n},(_,i)=>i)]);
}


function make(n,mask){const B=Array.from({length:n},()=>Array(n).fill(0));let k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){B[i][j]=(mask>>k++&1)?-1:1;B[j][i]=-B[i][j]}return B;}
function counts(B,w,d){
 const n=B.length,c=new Map(),M=Array.from({length:2*n},(_,a)=>Array.from({length:2*n},(_,b)=>{
  const i=a>>1,j=b>>1, s=1-2*(a&1),t=1-2*(b&1),e=1-2*(w>>i&1);
  return i===j?Number(a!==b&&s*e===1):Number(B[i][j]*s*t===1);
 }));
 function go(A,i){if(A.length===d){const x=canon(A.map(a=>A.map(b=>M[a][b])));c.set(x,(c.get(x)||0)+1);return}
  for(;i<=2*n-d+A.length;i++)go([...A,i],i+1);
 }go([],0);return c;
}
function cyclic(B,w){
 const n=B.length, e=i=>1-2*(w>>i&1);
 let c=0;for(let k=0;k<n;k++)for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(B[k][i]*B[k][j]*e(i)*e(j)===1)c++;
 return n*(n-1)*(n-2)/6-c/2;
}
let checks=0;
for(let n=3;n<=4;n++)for(let m=0;m<(1<<(n*(n-1)/2));m++){
 const B=make(n,m),Q=counts(B,0,4),P=counts(B,0,5),C=cyclic(B,0);
 for(let w=1;w<(1<<n);w++){
  const D=counts(B,w,4),E=counts(B,w,5),v=cyclic(B,w)-C;
  if([...new Set([...Q.keys(),...D.keys()])].some(h=>Q.get(h)!==D.get(h)))throw Error("four");
  if([...new Set([...P.keys(),...E.keys()])].some(h=>(E.get(h)||0)-(P.get(h)||0)!== (h===129||h===797?-2*v:h===556?4*v:0)))throw Error("five");
  checks++;
 }
}
const B=make(3,0);console.log({checks,example:[...counts(B,0,5)],flipped:[...counts(B,2,5)]});

~~~
