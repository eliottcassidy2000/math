# One faulty physical cell: exactly 129 elementary singleton diagrams can coexist

Among the [143 oriented public singleton diagrams](https://github.com/eliottcassidy2000/math/blob/9ad6066c00eb00ab856fac386931eda938e2d952/research/gauss-all-elementary-rules-exact-singleton-orbit-quotient.md), at most **129** can be distinguished with one wrong physical cell and no reread of that cell. This is an all-time obstruction: waiting longer does not make the other diagrams separable. A finite panel through tick six already distinguishes an optimal 129-diagram subcatalog. No hidden initial state is involved.

A pair is incompatible if its diagrams differ in at most two cells. For one or two differences, one can choose a single transcript within one error of both diagrams, regardless of any adaptive decisions. Conversely a family with pairwise distance at least three can be distinguished by a finite panel: take three witnesses for each pair and unite them. At a tick when two backgrounds differ, three distinct exterior cells already suffice.

## All-time certificate

Through tick four there are 70 conflicting pairs (23 at distance one); through tick five there are 39; through tick six there are 27 (14 at distance one). For those 27 pairs, the two rows already coincide from some tick T≤3. Agreement stays permanent: collect the triples seen on the common tail through tick eight. Both rules agree on these triples, and every five-letter word allowed by them outputs a triple in the same set. The local closure test rules out every possible later divergence, not merely divergence on a simulated prefix.

The nontrivial components of the resulting conflict graph have sizes 4,2,2,7,2,3,2. The only nonclique component has representatives 151,235,237,239,249,251,253. Its independence number is two (for example 237 and 251, and exhaustive checks of its 35 triples reject every triple). Each other nontrivial component has independence number one. Thus at least 14 diagrams must be discarded, and keeping 129 is attainable. This is an independent-set calculation over *diagram classes*, not distance between rule tables.

Rule 30 itself is isolated in the all-time conflict graph. On the full first-four-tick panel it is one cell away from Rule 62, and through five ticks two cells away. At tick six its minimum distance from another diagram is already six. Thus if only the question “is this the precomputed Rule 30 singleton diagram?” is asked, tick six is necessary and enough with one wrong cell, even though fully separating all diagrams is impossible.

## Replay

```js
function step(r,s,b){
 const q=[];
 for(let j=-1;j<=s.length;j++) q.push(r>>((s[j-1]??b)*4+(s[j]??b)*2+(s[j+1]??b))&1);
 return [q,r>>(7*b)&1];
}
function trace(r,M){
 let s=[1],b=0,A=[];
 for(let t=0;t<=M;t++){A.push([s,b]);[s,b]=step(r,s,b);}
 return A;
}
function classes(M){
 const m=new Map();
 for(let r=0;r<256;r++){const key=JSON.stringify(trace(r,M));if(!m.has(key))m.set(key,[]);m.get(key).push(r);}
 return [...m.values()];
}
function mask(A,T){
 let m=0;
 for(const [s,b] of A.slice(T))for(let i=-2;i<=s.length+1;i++)
   m|=1<<((s[i-1]??b)*4+(s[i]??b)*2+(s[i+1]??b));
 return m;
}

const G=classes(4), A=G.map(g=>trace(g[0],8));
function dist(i,j,T){
 let d=0;
 for(let t=1;t<=T;t++){
  const [s,b]=A[i][t],[u,c]=A[j][t];if(b!==c)return Infinity;
  for(let k=0;k<s.length;k++)d+=s[k]^u[k];
 }
 return d;
}
const E=[], counts=[];
for(let T=4;T<=6;T++){
 let one=0,two=0;
 for(let i=0;i<G.length;i++)for(let j=i+1;j<G.length;j++){
  const d=dist(i,j,T);if(d===1)one++;if(d===2)two++;
  if(d>2||T!==6)continue;
  const r=G[i][0],s=G[j][0];E.push([r,s]);
  let t=1;
  for(let u=1;u<=8;u++)if(JSON.stringify(A[i][u])!==JSON.stringify(A[j][u]))t=u+1;
  if(t>3)throw Error("late divergence");
  const W=mask(A[i],t);
  if((r^s)&W)throw Error("table disagreement");
  for(let x=0;x<32;x++){
   const q=[x>>2,(x>>1)&7,x&7];
   if(q.every(y=>(W>>y)&1)&&!((W>>q.reduce((z,y)=>2*z+((r>>y)&1),0))&1))
    throw Error("tail not invariant");
  }
 }
 counts.push([one,two]);
}
const seen=new Set(),components=[];
for(const r of new Set(E.flat())){
 if(seen.has(r))continue;
 const Q=[r];seen.add(r);
 for(let i=0;i<Q.length;i++)for(const [a,b] of E){
  const u=a===Q[i]?b:b===Q[i]?a:null;
  if(u!==null&&!seen.has(u)){seen.add(u);Q.push(u);}
 }
 let best=0;
 for(let h=1;h<1<<Q.length;h++){
  const S=new Set(Q.filter((_,i)=>(h>>i)&1));
  if(!E.some(([a,b])=>S.has(a)&&S.has(b)))best=Math.max(best,S.size);
 }
 components.push([Q.length,best]);
}
const i30=G.findIndex(g=>g[0]===30);
const first=[4,5,6].map(T=>Math.min(...G.map((_,j)=>j===i30?Infinity:dist(i30,j,T))));
if(counts.join(";")!=="23,47;14,25;14,13"||components.sort().join(";")!=="2,1;2,1;2,1;2,1;3,1;4,1;7,2"||
 G.length-components.reduce((s,[n,a])=>s+n-a,0)!==129||first.join()!=="1,2,6")throw Error("census");
```
