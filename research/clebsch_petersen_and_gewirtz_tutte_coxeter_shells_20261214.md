# One pair-labelled shell: Petersen at degree five, Tutte–Coxeter at ten

The [Clebsch support-chart equality](https://github.com/eliottcassidy2000/math/commit/5f7a76ef3237ef93130ed161672a9f80fc47324c) gives a Petersen second shell. The same pair labels on the **binary-Golay construction of the Gewirtz graph** reveal an extra exact dictionary: at every root, the second shell is the **distance-two graph of the line graph of Tutte–Coxeter**. Its distance-one precursor comes from the *opposite positions of two four-cycles*, not the original Gewirtz adjacency. This is a checked description of the known graphs, not a new triangle-free strongly regular graph or a resolution of Erdős #151.

Use [Brouwer's octad construction of Sims–Gewirtz](https://aeb.win.tue.nl/graphs/Sims-Gewirtz.html) and the [Cremona–Richmond incidence description of Tutte–Coxeter](https://math.ucr.edu/home/baez/visual_insight/20150815%20-%20Tutte-Coxeter%20Graph.html). The latter is the incidence graph on the 15 duads (pairs of six points) and 15 synthemes (partitions of the six points into pairs). The [Moore/Petersen/Golay atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/2430e8d915adfb9c5af918bc0c322303adcd490c) keeps valency, two-step codegree and physical incidence distinct; all three matter in this transfer.

## Pair labels give a 2-factor, without a graph search

Let G have strongly regular parameters (v,k,0,2), and distinguish a root. Its k neighbors are independent. For each pair of them, the two common neighbors are the root and exactly one other vertex, so the second shell is in bijection with the pairs of first-shell labels. If two second-shell vertices are adjacent, their labels are disjoint (otherwise they lie in a triangle with a first-shell vertex).

Fix a second-shell label e. Its neighboring labels form the edge list of an ordinary graph on the k−2 labels outside e. A label x outside e corresponds to a first-shell vertex nonadjacent to e, so it has two common neighbors with e, neither at the root nor in the first shell. Thus this edge list has degree two at each of its k−2 sites. In the Clebsch k=5 case the list must be a triangle, making the full pair graph KG(5,2), Petersen. With k=10 the list could a priori have several cycle types; the exact Golay replay below gives 4+4 for all 2,520 ordered root–second-shell pairs.

## Opposite positions construct the intermediate flag graph

For each Gewirtz second-shell vertex e, take as newly adjacent labels the two opposite pairs in each of its two local four-cycles. This gives four outgoing labels. In the replay the relation is symmetric; call its adjacency O. The 45 vertices of O lie in 30 triangles, every vertex in exactly two and every edge in exactly one. Hence making these triangles into vertices and the 45 two-triangle memberships into edges reconstructs a 30-vertex graph of which O is the line graph. The explicit isomorphism test matches it to the standard duad–syntheme incidence graph at each of the 56 roots.

If S is the original Gewirtz second-shell adjacency in the same labeling, the checked exact identity is
```
S = O² − O − 4I.
```
In particular adjacency of the original shell is exactly distance two in O. The diagonal 4 is the precursor degree, and the O term removes the unique shared triangle at adjacent positions. For example, the four chosen opposites of e lie in a square in S, where e itself is isolated among those five labels (all four are nonneighbors of e in S). Do not read the marked opposition as a subgraph of the old shell.

The spectral transfer gives a separate check. The point-side product of the standard incidence matrix is 3I plus the disjoint-pair graph on the 15 duads, with eigenvalues 6,1,−3 of multiplicities 1,9,5. The cubic incidence graph then has eigenvalues ±3,±2 and 0; its line graph O has spectrum 4^1,3^9,1^10,(−1)^9,(−2)^16. Applying t²−t−4 recovers S with spectrum 8^1,2^25,(−2)^9,(−4)^10. The incidence transfer from Clebsch to Gewirtz changes the shell graph rather than carrying its old adjacency along.

## Exact replay

Generate the 12-dimensional cyclic Golay words with the stated polynomial, extend by the parity bit, and retain weight-eight words containing bits zero and one but not two. The verifier checks the required strongly regular parameters directly for the resulting 56-vertex graph, then compares the derived incidence graph to the explicit six-symbol model by distance-preserving backtracking followed by an exact edge check. Integer operations only.
```js
function pop(x){let c=0;for(;x;x&=x-1)c++;return c;}
const Bin=(n)=>Array.from({length:n},(_,i)=>i);
function gewirtz(){
 const gen=(1<<11)|(1<<9)|(1<<7)|(1<<6)|(1<<5)|(1<<1)|1;const B=[];
 for(let v=0;v<4096;v++){
  let w=0;for(let i=0;i<12;i++)if(v>>i&1)w^=gen<<i;
  w|=(pop(w)&1)<<23;if((w&7)===3&&pop(w)===8)B.push(w);
 }
 if(B.length!==56)throw Error(B.length);
 return B.map(x=>B.map(y=>+(pop(x&y)===2)));
}
function clebsch(){
 const B=Bin(32).filter(x=>pop(x)%2===0);
 return B.map(x=>B.map(y=>+(pop(x^y)===4)));
}
function shell(A,k){
 const data=new Map(); const E=Bin(A.length);
 for(const u of E){
  const L=E.filter(v=>A[u][v]),D=E.filter(v=>v!==u&&!A[u][v]), lab=[];
  if(L.length!==k||D.length!==k*(k-1)/2)throw Error("degree");
  for(const v of E)if(v!==u){
   const c=L.filter(x=>A[v][x]).length;if(c!==(A[u][v]?0:2))throw Error("srg");
  }
  for(const v of D)lab[v]=L.map((a,i)=>A[v][a]?i:-1).filter(i=>i>=0);
  if(new Set(D.map(v=>lab[v].join())).size!==D.length)throw Error("pairs");
  for(const v of D){
   const rest=Bin(k).filter(i=>!lab[v].includes(i)),H=rest.map(()=>[]);
   for(const w of D)if(A[v][w]){
     const [a,b]=lab[w].map(i=>rest.indexOf(i));if(a<0||b<0)throw Error("intersecting");
     H[a].push(b);H[b].push(a);
   }
   if(H.some(T=>T.length!==2))throw Error("not 2 regular");
   const seen=new Set(),size=[];
   for(let a=0;a<H.length;a++)if(!seen.has(a)){
    const P=[a];seen.add(a);
    for(let i=0;i<P.length;i++)for(const j of H[P[i]])if(!seen.has(j)){seen.add(j);P.push(j);}
    size.push(P.length);
   }
   const key=size.sort((a,b)=>a-b).join("+");data.set(key,(data.get(key)??0)+1);
  }
 }
 return [...data];
}
function shellGraphs(A,u){
 const L=Bin(A.length).filter(v=>A[u][v]),D=Bin(A.length).filter(v=>v!==u&&!A[u][v]);
 const vLab=D.map(v=>L.reduce((z,r,i)=>z|(A[v][r]<<i),0));
 const S=D.map(v=>D.map(w=>A[v][w])),O=S.map(row=>row.map(()=>0));
 for(let v=0;v<D.length;v++){
  const sig=Bin(L.length).map(i=>{
   if(vLab[v]>>i&1)return 0;
   let b=0,count=0;
   for(let w=0;w<D.length;w++)if(S[v][w]&&(vLab[w]>>i&1)){count++;b|=vLab[w]^(1<<i);}
   if(count!==2||pop(b)!==2)throw Error("2-factor");
   return b;
  });
  for(let w=0;w<D.length;w++){
   const q=Bin(L.length).filter(i=>vLab[w]>>i&1);
   if(sig[q[0]]&&sig[q[0]]===sig[q[1]])O[v][w]=1;
  }
 }
 for(let i=0;i<O.length;i++)for(let j=0;j<O.length;j++){
  if(O[i][j]!==O[j][i])throw Error("symmetry");
  const m=O[i].reduce((z,x,k)=>z+x*O[k][j],0);
  if(m-O[i][j]-4*+(i===j)!==S[i][j])throw Error([u,i,j,m]);
 }
 return {O,S};
}
function triangles(A){
 const out=[];
 for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)if(A[i][j])
  for(let k=j+1;k<A.length;k++)if(A[i][k]&&A[j][k])out.push([i,j,k]);
 return out;
}
function levi(){
 const Q=Bin(64).filter(x=>pop(x)===2),D=[];
 for(let i=0;i<Q.length;i++)for(let j=i+1;j<Q.length;j++)for(let k=j+1;k<Q.length;k++)if((Q[i]|Q[j]|Q[k])===63)D.push([i,j,k]);
 if(Q.length!==15||D.length!==15)throw Error("standard Levi");
 return Bin(30).map(i=>Bin(30).map(j=>+(i<15&&j>=15?D[j-15].includes(i):j<15&&i>=15&&D[i-15].includes(j))));
}
function distances(A){
 return A.map((_,u)=>{
  const d=A.map(()=>-1),Q=[u];d[u]=0;
  for(let i=0;i<Q.length;i++)A[Q[i]].forEach((v,j)=>{if(v&&d[j]<0){d[j]=d[Q[i]]+1;Q.push(j);}});
  return d;
 });
}
function iso(A,B){
 const P=distances(A),Q=distances(B),f=A.map(()=>-1),used=Array(B.length).fill(false);
 function search(t){
  if(t===A.length)return true;
  let best=-1,can=null;
  for(let u=0;u<A.length;u++)if(f[u]<0){
   const V=[];
   for(let v=0;v<B.length;v++)if(!used[v]&&f.every((w,x)=>w<0||P[u][x]===Q[v][w]))V.push(v);
   if(can===null||V.length<can.length){best=u;can=V;if(V.length===0)return false;}
  }
  for(const v of can){f[best]=v;used[v]=true;if(search(t+1))return true;f[best]=-1;used[v]=false;}
  return false;
 }
 if(!search(0)||!A.every((row,i)=>row.every((v,j)=>v===B[f[i]][f[j]])))throw Error("not iso");
 return f;
}
const G=gewirtz(),standard=levi();
for(let v=0;v<G.length;v++){
 const {O,S}=shellGraphs(G,v),T=triangles(O);
 if(T.length!==30||O.some((row,i)=>T.filter(t=>t.includes(i)).length!==2||row.reduce((a,b)=>a+b,0)!==4))throw Error("line graph");
 for(let i=0;i<45;i++)for(let j=i+1;j<45;j++)if(T.filter(t=>t.includes(i)&&t.includes(j)).length!==O[i][j])throw Error("edge");
 const H=T.map((x,i)=>T.map((y,j)=>+(i!==j&&x.some(k=>y.includes(k)))));
 iso(H,standard);
}
if(JSON.stringify(shell(G,10))!=='[["4+4",2520]]'||JSON.stringify(shell(clebsch(),5))!=='[["3",160]]')throw Error("types");

```
