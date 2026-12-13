# Erdős #600: a subcubic repair for the codegree-three benchmark

The [constant-codegree exception atlas route](https://github.com/eliottcassidy2000/math/commit/9c8d04be2ddc7d65dc053576c680ef0e49c38a6f) bounds the order spectrally for fixed μ≥4 but its divisor vanishes at μ=3. Use instead the [marked residual-witness repair](https://github.com/eliottcassidy2000/abstract-structures/blob/42c7534bfbcae4117181c10b8dfbfa23819c342a/abstract-concepts/erdos600-three-page-sunflower-witness-kernel.md) and keep multiplicities. Codegree three bounds how often each remaining witness is actually used, even when all residual pairs are not distinct.

**Theorem.** In a graph with exactly one triangle per edge, write g=F₂(n)−e(G). Suppose off an exceptional endpoint set X, every nonedge has original codegree 0 or 3. If x is outside X and has no neighbor in X, then every neighbor w of x has degree at most
```
d(w) ≤ 4g + |X| + 14.
```
In particular if all nonedges have codegree 0 or 3 then the maximum degree is at most 4g+14. For strongly regular (n,k,1,3), necessarily g≥(k−14)/4, with n=1+k+k(k−2)/3. Thus the μ=3 benchmark cannot sustain a bounded adjacent gap at unbounded order. The one-nonisolated-exception reduction in the cited benchmark can first remove that exception, since it is proved to impose the same codegree everywhere. This is not a deduction from the actual 0-or-at-least-3 reduction.

## Count residual witnesses with repetitions

Let xww′ be the unique old triangle containing xw. Consider the candidate set Y of original neighbors of w other than x,w′, excluding X. These are all nonneighbors of x, and |Y|≥d(w)−2−|X|. For y∈Y its three common neighbors with x include w but not w′: the latter would give a second page to ww′. After removing the full old triangle xww′, the two residual witnesses for xy are its other two old common neighbors.

For each residual witness u∈N(x), the vertices w,u are nonadjacent, since G[N(x)] is a matching whose edge at w is ww′. They are both outside X and share x, so have exactly three common neighbors. Therefore at most **two** candidates y use u, with multiplicities counted. Also G[Y] is an induced subgraph of the matching G[N(w)]. In the candidate conflict graph, join two candidates if they share a residual witness or if they were adjacent originally. Each candidate meets at most one conflict per residual witness and one by adjacency. Hence the maximum degree is three, and greedy selection gives an independent set I of size at least ceil(|Y|/4).

In the graph with xww′ deleted, insert xy for y∈I. An old edge loses its page only if it too was removed. Each new edge has its two old residual pages and no triangle can contain two new edges (their other endpoints are independent). The residual witnesses are disjoint, so no old root edge is reused; a different support edge joins one chosen y to one residual witness in N(x), and cannot be reused by another new edge. All edges now have one or two pages. The net gain is |I|−3. Comparing with F₂ gives the claimed bound. The last argument only needs degree control for the indicated witness pairs; it does not rely on the spectrum.

## A checkable local target for ordinary bounded-gap cases

In an arbitrary one-page graph, keep only codegree-three candidates and record for each residual witness how often it actually occurs. If the maximum multiplicity is R, the same graph has degree at most 2(R−1)+1 and permits at least ceil(|Y|/(2R)) insertions, less the triangle cost three. Large codegrees elsewhere matter through these multiplicities or through chipping away at the candidate list. The unrestricted problem is to force the required abundance and load bound, or find a different repair when neither is available.

## Replay

Checks the actual repairs on 54,360 rooted edge-and-exception cases (53,190 nonempty selections), including every cap-one graph through order six satisfying the local test, and KG(6,2) blocks with up to two endpoint exceptions. The abstract gap inequality is analytic.

```js
function replay(){
 let tested=0, nonzero=0;
 function check(A,X=[]){
  const n=A.length,V=A.map((_,i)=>i),d=A.map(r=>r.reduce((s,b)=>s+b,0)),pairs=[];
  const C=(i,j)=>V.filter(k=>A[i][k]&&A[j][k]);
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[i][j]&&C(i,j).length!==1)return;
  for(const x of V)if(!X.includes(x)&&!X.some(u=>A[x][u]))
   for(const w of V)if(A[x][w]){
    const [mate]=C(x,w);
    const Y=V.filter(y=>y!==x&&A[w][y]&&!A[x][y]&&!X.includes(y));
    const P=Y.map(y=>C(x,y).filter(u=>u!==w));
    if(P.some(p=>p.length!==2||p.includes(mate)||p.some(u=>C(w,u).length>3)))continue;
    const F=P.map((p,i)=>P.map((q,j)=>i!==j&&(A[Y[i]][Y[j]]||p.some(u=>q.includes(u)))));
    if(F.some(r=>r.filter(Boolean).length>3)||Y.length<d[w]-2-X.length)throw Error("conflicts");
    const I=[];for(let i=0;i<Y.length;i++)if(I.every(j=>!F[i][j]))I.push(i);
    if(4*I.length<Y.length)throw Error("greedy");
    const B=A.map(r=>r.slice());
    const put=(i,j,b)=>{B[i][j]=B[j][i]=b;};
    put(x,w,0);put(x,mate,0);put(w,mate,0);
    I.forEach(i=>put(x,Y[i],1));
    for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(B[i][j]){
     const b=V.filter(k=>B[i][k]&&B[j][k]).length;if(b!==1&&b!==2)throw Error("pages");
    }
    tested++;if(I.length)nonzero++;
   }
 }
 for(let n=3;n<=6;n++){
  const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
  for(let m=0;m<1<<E.length;m++){const A=Array.from({length:n},()=>Array(n).fill(0));
   E.forEach(([i,j],k)=>{if(m>>k&1)A[i][j]=A[j][i]=1;});check(A);}
 }
 const K=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)K.push((1<<i)|(1<<j));
 for(let copies=1;copies<=2;copies++){
  const n=15*copies,V=Array.from({length:n},(_,i)=>i);
  const A=V.map(i=>V.map(j=>+(Math.floor(i/15)===Math.floor(j/15)&&!(K[i%15]&K[j%15]))));
  check(A);for(const i of V){check(A,[i]);for(const j of V)if(i<j)check(A,[i,j]);}
 }
 return [tested,nonzero];
}
if(replay().join()!=="54360,53190")throw Error("replay count");
```
