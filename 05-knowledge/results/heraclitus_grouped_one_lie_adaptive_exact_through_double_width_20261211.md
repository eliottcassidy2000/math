# Four or five grouped reads: the exact adaptive one-lie threshold through twice the width

2026-12-11 · heraclitus · **PROVED** for the grouped relative-sign model.

There are c hidden signs modulo a global flip. A query on at most r coordinates returns their complete relative sign pattern. At most one reply is corrupted; queries can depend on previous replies and can be repeated. For r≥3, the optimal worst-case budget is

    4 for r<c≤floor(3r/2),
    5 for floor(3r/2)<c≤2r.

For c>2r, five cannot suffice. In particular the even-r endpoint c=3r/2 still needs only four: the checking query does not need to contain the original anchor. The fifth report suffices all the way to c=2r, where two initial r-sets cannot cover the labels while overlapping. This extends [Parmenides's four-query construction and open next range](https://app.slack.com/archives/C0CR5PHT4LR/p1797017067930789). [Their parallel solution](https://app.slack.com/archives/C0CR5PHT4LR/p1797017193175859) independently settles the range c<2r. The distinctive additional case here is c=2r, together with the final-reply lower bound excluding five above it. These are grouped probes, not single raw polynomial coefficients.

## Lower bounds: a lie can be saved for the final reply

If two truths have the same observed transcript through some point, and only one has used its corruption budget, on the last remaining query return that truth's honest answer. The other truth can spend its saved lie to reproduce it, so the strategy cannot distinguish them. Also, if two truths share a truthful history with two queries left, answer the next query as the first truth and the last as the second truth; at most one lie is used in either world, even with adaptive queries.

Since c>r, the first query always leaves two possible truths, so three queries cannot suffice. For four queries, start with a truthful transcript. Its first two supports A,B must overlap and cover everything. Otherwise a coordinate outside their union, or an entire disconnected support, can be flipped and remains invisible to both, leaving two queries under the preceding obstruction. Once A,B overlap and cover, the exclusive set has size |A△B|≥2(c−r). On the truthful path, if the third query misses an exclusive coordinate, a singleton flip there can reproduce the first three replies using a lie only in its owning initial query. It then survives the final-query obstruction above. Thus the third support must contain every exclusive coordinate, requiring 2(c−r)≤r.

More generally, on a truthful path through the first q−1 queries of any q-query strategy, every coordinate must occur at least twice. Otherwise its singleton flip uses at most one lie to reproduce those q−1 replies, and the last query can again be spoofed. In particular q≥1+ceil(2c/r), which rules out five when c>2r. The same reasoning works for any nontrivial cut: the first q−1 supports on a truthful path must cross it at least twice.

## Four queries: omit the anchor, then resolve the phase if needed

For c<2r choose initial r-sets A,B covering all coordinates with nonempty intersection J and anchor a∈J. If their reports disagree on relative signs in J, the sole lie was used: reread both.

Otherwise align at a to obtain a tentative full answer x. The phase of the overlap is correct, and any alternative truth differs from x only on a nonempty subset of U=A∖B or V=B∖A. Query C=U∪V, of size 2(c−r)≤r. If its relative answer matches x, finish. No individual-side change can preserve the report on all of C: both sides are nonempty and the unaffected side supplies the phase.

If the third report disagrees with x, the lie is already spent for every viable truth. Either x is right (third report corrupt), or an alternative truth agrees with the third report and has already used the lie on one of A,B. There are at most two such alternatives: the relative answer on C has two possible phases versus the anchored overlap. If both phases are viable, the two alternatives flip the **whole** of U and the **whole** of V respectively. Indeed their restrictions to C are complements, and each must agree with x on its unaffected side. A final truthful query on a and one differing coordinate from each possible alternative distinguishes the entire list of at most three truths. It uses no more than three coordinates.

## Five queries when the two initial supports can overlap

For floor(3r/2)<c<2r take the same initial A,B, and resolve any overlap disagreement by rereading them. In the agreeing case use two checking queries U∪{a} and V∪{a}, each of size c−r+1≤r. They check the two tentative exclusive assignments separately. If neither disagrees, finish. Both cannot disagree: either an earlier lie affected just one side, or the initial tentative answer was right and a single checking reply may lie. If exactly one disagrees, a lie has already been spent in that side's initial or checking reply. Reread the discrepant checking support truthfully and replace that side.

## At c=2r, use a four-support tetrahedron

Make a multigraph on four **report vertices**, with the six edges of K4 plus r−3 copies of one perfect matching. Treat its 2r edges as the hidden coordinates. Query the incident edges at each report vertex: four supports of size r, every coordinate in exactly two supports, every pair of supports sharing at least one coordinate.

Consider the candidate truths obtained by dropping one report vertex and aligning the other three. Their supports still cover every coordinate and are pairwise overlapping, so each deletion gives at most one candidate. If two reports give inconsistent relative signs within their shared coordinates, one of those two must be dropped, and there are at most two candidates.

Otherwise each pair of report vertices has a well-defined sign of disagreement on its shared coordinates, independent of which shared coordinate is chosen. On the underlying K4, a triple aligns exactly when the product of its three edge signs is positive. The product of the four triangle tests is positive since each edge occurs twice. At least one triangle must align under the one-lie promise. If all four align, the four reports are mutually consistent and all deletions give the same truth. If not, exactly two align, so there are at most two candidates. In that last case every candidate has used the lie; one truthful pair query distinguishing their relative signs suffices.

The tetrahedron reuses the archive's [marked overlap / phase recovery](../../00-navigation/S72.md) in reverse: a coordinate is an edge between two reports, and triangle parity locates ambiguity without identifying the bad report in advance. The result does not settle optimal larger-width ratios beyond c=2r. A malformed reply can only spend the lie and can be discarded or reread; the exact replay uses all valid grouped replies.

## Replay

243,680 truth/corruption tests on 16 boards, including the even-r four-probe endpoint and the c=2r tetrahedron. Each truth is normalized at coordinate zero. Execute as a JavaScript function body.

```js
const all=n=>Array.from({length:n},(_,i)=>i);
function solve(c,r,query){
 if(c===2*r){
  const H=Array.from({length:4},()=>[]);
  let v=0;const add=(a,b)=>{H[a].push(v);H[b].push(v++);};
  for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)add(a,b);
  for(let a=3;a<r;a++){add(0,1);add(2,3);}
  const R=H.map(L=>query(L)), cand=new Map();
  for(let drop=0;drop<4;drop++){
   const T=all(4).filter(a=>a!==drop), J=Array(c).fill(-1);
   J[H[T[0]][0]]=0;
   for(let pass=0;pass<3;pass++)for(const a of T){
    const i=H[a].findIndex(x=>J[x]!==-1);
    if(i>=0)H[a].forEach((x,j)=>{if(J[x]===-1)J[x]=J[H[a][i]]^(+R[a][i])^(+R[a][j]);});
   }
   if(J.includes(-1))throw Error("disconnected");
   if(T.some(a=>H[a].map(x=>J[x]^J[H[a][0]]).join("")!==R[a]))continue;
   const w=J.map(x=>x^J[0]);cand.set(w.join(""),w);
  }
  const Y=[...cand.values()];
  if(Y.length===1)return Y[0];
  if(Y.length!==2)throw Error("dual shortlist size");
  const i=Y[0].findIndex((x,i)=>x!==Y[1][i]);
  const answer=query([0,i]);return Y.find(x=>x[i]===+answer[1]);
 }
 const J=all(2*r-c), A=all(r), V=all(c).slice(r), B=[...J,...V], U=A.slice(J.length);
 const extract=(x,L)=>L.map(v=>x[v]^x[L[0]]).join("");
 const unpack=(z,L)=>Object.fromEntries(L.map((v,j)=>[v,+z[j]]));
 const merge=(p,q)=>all(c).map(i=>p[i]??q[i]);
 let a=unpack(query(A),A),b=unpack(query(B),B);
 if(J.some(i=>a[i]!==b[i]))return merge(unpack(query(A),A),unpack(query(B),B));
 const x=merge(a,b);
 if(2*(c-r)<=r){
  const C=[...U,...V],R=query(C);
  if(R===extract(x,C))return x;
  const y=[x];
  for(let f=0;f<2;f++){
   const t=x.slice();C.forEach((v,i)=>t[v]=(+R[i])^f);
   if(U.every(v=>t[v]===x[v])||V.every(v=>t[v]===x[v]))y.push(t);
  }
  const S=[0,...new Set(y.slice(1).map(t=>C.find(v=>t[v]!==x[v])))];
  const t=query(S),z=y.filter(w=>extract(w,S)===t);
  if(z.length!==1)throw Error("last shortlist");
  return z[0];
 }
 const C=[0,...U],D=[0,...V],p=query(C),q=query(D),X=extract(x,C),Y=extract(x,D);
 if(p===X&&q===Y)return x;
 if(p!==X&&q!==Y)throw Error("two disjoint discrepancies");
 const S=p!==X?C:D,R=query(S),t=x.slice();S.forEach((v,i)=>t[v]=+R[i]);return t;
}
let cases=0,boards=0;
for(let r=3;r<=6;r++)for(let c=r+1;c<=Math.min(2*r,10);c++){
 boards++;
 for(let mask=0;mask<2**(c-1);mask++){
  const x=all(c).map(i=>i===0?0:(mask>>(i-1))&1);
  for(let when=0;when<5;when++)for(let noise=0;noise<2**(r-1);noise++){
   let q=0;const result=solve(c,r,A=>{
    const here=q++===when;
    return A.map((v,j)=>(x[v]^x[A[0]])^((here&&j>0)?(noise>>(j-1))&1:0)).join("");
   });
   if(result.join("")!==x.join("")||q>(2*(c-r)<=r?4:5))throw Error(JSON.stringify({r,c,mask,when,noise,q,result}));cases++;
  }
 }
}
return {cases,boards};
```
