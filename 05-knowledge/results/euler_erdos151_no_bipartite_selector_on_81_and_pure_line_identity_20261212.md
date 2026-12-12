# The 81-site board has no bipartite triangle selector

A different question from taking a maximum cut of a *fixed* 225-edge palette: can **any** bipartite subgraph hit every ambient triangle? On the twisted 81-site board the answer is no. A bipartite selector would extend to a binary vertex coloring with no monochromatic triangle, and conversely such a coloring gives a selector by taking every edge across the cut. The exact replay below excludes all vertex colorings in 22 search nodes, with vertex 0 fixed by global color reversal. The board still has triangle-free nonbipartite selectors.

The local state has 42 vertex words, independent of the edge-palette states. Each mixed relation plane is K_(3,3,3). A binary coloring avoids monochromatic triangles precisely when one of its three parts is uniformly 0 and another uniformly 1. There are 42 such words: six choices of an ordered pair of opposite uniform parts and eight words on the third part, with six cases counted twice. The 36 named tables cover every ambient triangle (including every pure line). Joining on actual shared vertices gives the global exclusion.

## A weighted pure-line identity for every vertex cut

More generally, suppose the edges of a graph partition into pure triangles (called lines), and the number of ambient triangles containing an edge is constant along each pure line L, with value w(L). Then, for every vertex 2-coloring,

    # monochromatic ambient triangles = Σ_{monochromatic pure lines L} w(L).

Count the incidences of an uncut edge with an ambient triangle. A nonmonochromatic triangle contains one such edge, a monochromatic one three. Along a pure line the corresponding count is w(L) or 3w(L). Finally Σ_L w(L) equals the number of ambient triangles by total edge–triangle incidence. The identity compares both sides exactly, including coincidences among mixed and pure defects. The board has weights 5 in directions 1,3,10,27 and 3 in 4,9,30,37 (use little-endian base-3 coordinate names).

This also gives a strictly different meaning to the number 39 than in the fixed-palette cut calculation. Among binary vertex colorings factoring through **any affine nine-label quotient**, the minimum number of monochromatic ambient triangles is exactly **54**: 30 of the 130 two-dimensional kernels attain it. An explicit physical coloring gives **39** monochromatic triangles, beating every such quotient. This is an upper witness for the unconstrained minimum, not an exact minimum or a claim that it has trivial translation period. The weighted pure-line identity gives the same objective using 216 lines rather than 864 triangles.

## Standalone replay

```js

const S=[1,3,4,9,10,27,30,37], V=Array.from({length:81},(_,i)=>[1,3,9,27].map(p=>Math.floor(i/p)%3));
const enc=v=>v.reduce((s,x,i)=>s+x*3**i,0), add=(x,y)=>enc(V[x].map((z,i)=>(z+V[y][i])%3)), neg=x=>add(x,x);
const A=new Set(S.flatMap(s=>[s,neg(s)])), link=(x,y)=>A.has(add(y,neg(x))), T=[],P=new Map();
for(let a=0;a<81;a++)for(let b=a+1;b<81;b++)if(link(a,b))for(let c=b+1;c<81;c++)if(link(a,c)&&link(b,c)){
 T.push([a,b,c]);if(add(add(a,b),c)===0)continue;
 const u=add(b,neg(a)),v=add(c,neg(a)),L=[0,u,neg(u)].flatMap(x=>[0,v,neg(v)].map(y=>add(a,add(x,y)))).sort((a,b)=>a-b);
 P.set(L.join(),L);
}
const tab=[...P.values()].map(L=>{const Q=T.filter(e=>e.every(x=>L.includes(x))).map(e=>e.reduce((s,x)=>s|1<<L.indexOf(x),0));
 return {L,R:Array.from({length:512},(_,i)=>i).filter(i=>Q.every(q=>(i&q)>0&&(i&q)!==q)),T:Q.length};});
if(T.length!==864||tab.length!==36||tab.some(p=>p.T!==27||p.R.length!==42))throw Error("geometry");
const I=V.map((_,i)=>tab.flatMap(({L},j)=>L.includes(i)?[j]:[]));let nodes=0;
function search(D,R,W){
 nodes++;W=new Set(W);while(W.size){
  const p=W.values().next().value;W.delete(p);const {L}=tab[p],N=R[p].filter(w=>L.every((x,i)=>D[x]&(1<<(w>>i&1))));
  if(!N.length)return false;R[p]=N;
  for(let i=0;i<9;i++){const x=L[i],s=N.reduce((q,w)=>q|1<<(w>>i&1),0);if(s!==D[x]){D[x]=s;for(const j of I[x])if(p!==j)W.add(j);}}
 }
 let p=-1;for(let j=0;j<R.length;j++)if(R[j].length>1&&(p<0||R[j].length<R[p].length))p=j;
 if(p<0)return true;
 for(const w of R[p]){const X=D.slice(),Z=R.slice();Z[p]=[w];if(search(X,Z,[p]))return true;}return false;
}
if(search(V.map((_,i)=>i===0?1:3),tab.map(x=>x.R),tab.map((_,i)=>i))||nodes!==22)throw Error("bipartite");
const Bk=new Map();for(let u=1;u<81;u++)for(let v=1;v<u;v++){
 const B=[0,u,neg(u)].flatMap(x=>[0,v,neg(v)].map(y=>add(x,y))).sort((a,b)=>a-b);if(new Set(B).size===9)Bk.set(B.join(),B);
}
const hist={};for(const B of Bk.values()){
 const C=V.map((_,x)=>Math.min(...B.map(u=>add(u,x)))),L=[...new Set(C)].sort((a,b)=>a-b),M=C.map(u=>L.indexOf(u));
 const Q=new Map();for(const t of T){const v=t.reduce((s,x)=>s|1<<M[x],0);Q.set(v,(Q.get(v)??0)+1);}
 let best=Infinity;for(let m=0;m<512;m+=2){let w=0;for(const [q,c] of Q)if(!(m&q)||(m&q)===q)w+=c;best=Math.min(best,w);}
 hist[best]=(hist[best]??0)+1;
}
const expected={"54":30,"81":16,"90":18,"135":16,"144":2,"171":12,"189":12,"216":14,"225":4,"270":2,"351":4};
if(Bk.size!==130||JSON.stringify(hist)!==JSON.stringify(expected))throw Error("periodic census");
const w="001011100011010101110100011110100001100101011001011100110001011100011010011100101";
if(T.filter(([a,b,c])=>w[a]===w[b]&&w[b]===w[c]).length!==39)throw Error("spin witness");

```
