# Coupled star repair: 401 order-62 pairs cannot gain

For the pinned 648-edge graph at order 62, consider changing only edges incident to a pair of centers. After removing the centers, draw the residual support graph using edges with zero or one remaining page. **For every pair whose support components all have at most 14 vertices, no two-center rewiring can gain an edge.** There are 401 such pairs, including all 43 pairs of copies of a single old fiber. The search imposes no bound on how many edges change and allows adding or dropping the edge joining the two centers.

For the 43 same-fiber pairs the strongest possible repair *requiring* the edge between the two centers has **642 edges**. The eight centers from the [one-center plateau](https://github.com/eliottcassidy2000/math/blob/2101836ac9d8b72c5e6e3da76b7cd3bb088d5903/research/weil_erdos600_order62_all_single_center_rewirings_exact_648_647_20261214.md) yield four same-fiber pairs, and on those pairs the mutual edge is impossible. There remain 1490 pairs outside the small-component test. The [unrestricted target at this order](https://github.com/eliottcassidy2000/math/blob/13012b5dc87f1fd603d680e4d4b46057553222ec/research/erdos600_order62_cap_one_upper_651_20261214.md) is not reached.

## Exact local test with the shared-neighbor mark

Write the centers as \(v,w\), residual graph as \(Q\), and proposed neighborhoods in \(Q\) as \(S,T\). The mutual-edge bit is \(h\in\{0,1\}\). Each edge of \(Q\) with \(j\) surviving pages gets one more page if its endpoints lie in \(S\) and one more if they lie in \(T\). Thus:

- For old page count zero, at least one of \(S,T\) must contain the two endpoints.
- For count one, they cannot both contain the two endpoints.
- For count two, neither can contain the two endpoints.

For each member of \(S\), its spoke page count is its degree in \(Q[S]\) plus \(h\) if it also belongs to \(T\); use the symmetric rule for \(T\). If \(h=1\), its pages on \(vw\) are exactly \(S\cap T\), which must have size one or two. These conditions together are necessary and sufficient. In particular old-edge page count one is a coupled conflict, not two independent capacity allowances. This is the two-center extension of the [forced-site/support/conflict dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/db0333e9b978038b27c3cee140e6ee752bf9735d/concepts/marks/star-reattachment-forced-sites-support-conflicts.md).

Enumerate \((S,T)\) inside each residual support component. Between components the only pair constraints are the separate saturation conflicts for \(S\) and \(T\); also carry at most two shared sites globally if \(h=1\). This separates true edges from the conflict graph. The remaining score upper bound sums the best compatible per-component counts (ignoring conflicts between unprocessed components). A memo key needs the two forbidden joins restricted to the remaining cohorts, the shared count, and whether the exchange symmetry between centers has already been broken. For the broad slice the search only asks whether the sum can exceed the number of old edges incident to the centers. For same-fiber mutual-edge runs it optimizes without that incumbency threshold, then checks a winning adjacency from scratch.

## Certificate and scope

There are 32 explicitly verified graph automorphisms preserving the fiber mark: base label changes preserving all block counts, with an optional simultaneous exchange of the first two copy indices. They reduce the 401 qualifying pairs to 39 representatives and the 43 same-fiber pairs to nine. For the latter, the optimum number of incident edges when \(vw\) is required is:

| Centers | Orbit size | Original incident edges | Best with mutual edge |
|---|---:|---:|---:|
| 0,1 | 4 | 36 | 30 |
| 0,2 | 8 | 38 | 31 |
| 6,7 | 4 | 38 | 31 |
| 6,8 | 8 | 39 | 31 |
| 12,13 | 4 | 40 | impossible |
| 32,33 | 1 | 48 | 27 |
| 34,35 | 8 | 46 | 34 |
| 50,51 | 2 | 44 | 33 |
| 52,53 | 4 | 44 | 25 |

The first row gives the overall best of 642 edges. The scope is a vertex-centered slice of one explicit graph, not an upper bound on \(F_2(62)\).

## Standalone replay

```js
function witness62(){
 const pair=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)pair.push([i,j]);
 function has(u,v){
  if(v<12)return u<6&&v>=6&&u!==v-6;
  if(u<12)return pair[v-12].includes(u%6);
  return pair[u-12].every(x=>!pair[v-12].includes(x));
 }
 const big=new Set([0,1,2,3,6,7,10,11]);let k=0;
 const fibers=Array.from({length:27},(_,v)=>Array.from({length:big.has(v)?3:2},()=>k++));
 const A=Array.from({length:k},()=>new Uint8Array(k));
 for(let i=0;i<27;i++)for(let j=i+1;j<27;j++)for(let z=j+1;z<27;z++)if(has(i,j)&&has(i,z)&&has(j,z)){
  const F=[i,j,z].map(v=>fibers[v]).sort((a,b)=>b.length-a.length);
  for(let p=0;p<3;p++)for(let q=p+1;q<3;q++)for(let a=0;a<F[p].length;a++)for(let b=0;b<F[q].length;b++){
   if(a===b&&p===0&&F[0].length===3&&(q===1||F[2].length===3))continue;
   A[F[p][a]][F[q][b]]=A[F[q][b]][F[p][a]]=1;
  }
 }
 let pages=[0,0,0];
 for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)if(A[i][j]){
  let p=0;for(let v=0;v<k;v++)p+=A[i][v]&A[j][v];
  if(p<1||p>2)throw Error("invalid page count");pages[p]++;
 }
 if(k!==62||pages[1]!==48||pages[2]!==600)throw Error("wrong graph");
 return A;
}




function twoHubs(A, cases){
const n=A.length,G=Array.from({length:n},()=>new Uint8Array(n)),m=Array.from({length:n},(_,i)=>1n<<BigInt(i));
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[i][j])for(let k=0;k<n;k++)if(A[i][k]&&A[j][k]){G[i][j]++;G[j][i]++}
const pc=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
const out=[];
for(const [v,w] of cases){
const present=Array.from({length:n},(_,i)=>i).filter(i=>i!==v&&i!==w),P=Array.from({length:n},()=>[]),C=Array(n).fill(0n),zero=Array.from({length:n},()=>[]);
for(const i of present)for(const j of present)if(i<j&&A[i][j]){
 const d=G[i][j]-(A[i][v]&A[j][v])-(A[i][w]&A[j][w]);
 if(d===2){C[i]|=m[j];C[j]|=m[i];}
 else {P[i].push(j);P[j].push(i);if(d===0){zero[i].push(j);zero[j].push(i);}}
}
const unseen=new Set(present), groups=[];
while(unseen.size){const L=[unseen.values().next().value];unseen.delete(L[0]);for(const i of L)for(const j of P[i])if(unseen.delete(j))L.push(j);groups.push(L);}
const degree=A[v].reduce((s,x)=>s+x,0)+A[w].reduce((s,x)=>s+x,0)-A[v][w];
const outItem={v,w,degree,by:[]};
for(const h of [0,1]){
 const components=[];
 for(const L of groups){
  const ll=L.length;
  if(ll>20)throw Error("large component");
  if(ll===1&&!h)continue;
  let iz=0n;const E=[],b1=[];for(let i=0;i<ll;i++)for(let j=i+1;j<ll;j++)if(P[L[i]].includes(L[j])){E.push((1<<i)|(1<<j));b1.push(!zero[L[i]].includes(L[j]));if(!b1.at(-1))iz|=1n<<BigInt(E.length-1);}
  const px=L.map(i=>P[i].reduce((s,j)=>s|(1<<L.indexOf(j)),0));
  const choices=[];
  for(let S=0;S<(1<<ll);S++){
   let M=0n,B=0n,need=0,full=0,ok=true;
   for(let z=S;z;z&=z-1){let i=31-Math.clz32(z&-z),p=pc(px[i]&S);
    if(p>2||p===0&&!h){ok=false;break}
    if(!p)need|=1<<i;
    if(p===2)full|=1<<i;
    M|=m[L[i]];B|=C[L[i]];
   }
   if(!ok||(M&B)||pc(need)>2)continue;
   let Z=0n,U=0n;
   for(let i=0;i<E.length;i++)if((S&E[i])===E[i]){if(b1[i])U|=1n<<BigInt(i);else Z|=1n<<BigInt(i);}
   choices.push({S,M,B,need,full,Z,U,card:pc(S)});
  }
  const O=[];
  for(const a of choices)for(const b of choices){
   if((a.Z|b.Z)!==iz||(a.U&b.U))continue;
   const shared=a.S&b.S;
   const sh=h?pc(shared):0;
   if(h&&(sh>2||(shared&(a.full|b.full))||((a.need|b.need)&~shared)))continue;
   O.push({a,b,sh,c:a.card+b.card});
  }
  O.sort((a,b)=>b.c-a.c); if(!O.length){components.length=0;break}
  components.push(O);
 }
 if(!components.length){outItem.by.push({h,best:-1,nodes:0});continue;}
 components.sort((a,b)=>a.length-b.length);
 const suffix=Array(components.length+1).fill(0);
 for(let i=components.length-1;i>=0;i--)suffix[i]=suffix[i+1]+components[i][0].c;
 let nodes=0;const memo=components.map(()=>new Map()), future=Array(components.length+1).fill(0n);for(let i=components.length-1;i>=0;i--){future[i]=future[i+1];for(const o of components[i])future[i]|=o.a.M|o.b.M;}
 let best=degree, pair=[0n,0n];
 function rec(i,c,S,T,F,J,shared,or){
  nodes++;
  if(c+suffix[i]+h<=best)return;
  if(i===components.length){
   if(h&&!shared)return;
   best=c+h;pair=[S,T];return;
  }
  let key=F&future[i],other=J&future[i];if(key>other&&or)[key,other]=[other,key];key=(key<<66n)|(other<<4n)|BigInt(shared*2+Number(or));const before=memo[i].get(key);if(before!==undefined&&before>=c)return;if(memo[i].size<150000)memo[i].set(key,c);
   if(i+2<components.length){let wsum=0;for(let z=i;z<components.length;z++){const next=components[z].find(o=>!(o.a.M&F)&&!(o.b.M&J)&&shared+o.sh<=2);if(!next)return;wsum+=next.c;}if(c+wsum+h<=best)return;}
  for(const o of components[i]){
   if(c+o.c+suffix[i+1]+h<=best)break;
   if(o.a.M&F||o.b.M&J||shared+o.sh>2)continue;
   if(!or&&o.a.S>o.b.S)continue;
   rec(i+1,c+o.c,S|o.a.M,T|o.b.M,F|o.a.B,J|o.b.B,shared+o.sh,or||o.a.S!==o.b.S);
  }
 }
 rec(0,0,0n,0n,0n,0n,0,false);
 const lists=pair.map(x=>present.filter(i=>m[i]&x));outItem.by.push({h,best,nodes,lists});
}
out.push(outItem);
}
return out;
}

function twoHubsExact(A, cases){
const n=A.length,G=Array.from({length:n},()=>new Uint8Array(n)),m=Array.from({length:n},(_,i)=>1n<<BigInt(i));
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[i][j])for(let k=0;k<n;k++)if(A[i][k]&&A[j][k]){G[i][j]++;G[j][i]++}
const pc=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
const out=[];
for(const [v,w] of cases){
const present=Array.from({length:n},(_,i)=>i).filter(i=>i!==v&&i!==w),P=Array.from({length:n},()=>[]),C=Array(n).fill(0n),zero=Array.from({length:n},()=>[]);
for(const i of present)for(const j of present)if(i<j&&A[i][j]){
 const d=G[i][j]-(A[i][v]&A[j][v])-(A[i][w]&A[j][w]);
 if(d===2){C[i]|=m[j];C[j]|=m[i];}
 else {P[i].push(j);P[j].push(i);if(d===0){zero[i].push(j);zero[j].push(i);}}
}
const unseen=new Set(present), groups=[];
while(unseen.size){const L=[unseen.values().next().value];unseen.delete(L[0]);for(const i of L)for(const j of P[i])if(unseen.delete(j))L.push(j);groups.push(L);}
const degree=A[v].reduce((s,x)=>s+x,0)+A[w].reduce((s,x)=>s+x,0)-A[v][w];
const outItem={v,w,degree,by:[]};
for(const h of [0,1]){
 const components=[];
 for(const L of groups){
  const ll=L.length;
  if(ll>20)throw Error("large component");
  if(ll===1&&!h)continue;
  let iz=0n;const E=[],b1=[];for(let i=0;i<ll;i++)for(let j=i+1;j<ll;j++)if(P[L[i]].includes(L[j])){E.push((1<<i)|(1<<j));b1.push(!zero[L[i]].includes(L[j]));if(!b1.at(-1))iz|=1n<<BigInt(E.length-1);}
  const px=L.map(i=>P[i].reduce((s,j)=>s|(1<<L.indexOf(j)),0));
  const choices=[];
  for(let S=0;S<(1<<ll);S++){
   let M=0n,B=0n,need=0,full=0,ok=true;
   for(let z=S;z;z&=z-1){let i=31-Math.clz32(z&-z),p=pc(px[i]&S);
    if(p>2||p===0&&!h){ok=false;break}
    if(!p)need|=1<<i;
    if(p===2)full|=1<<i;
    M|=m[L[i]];B|=C[L[i]];
   }
   if(!ok||(M&B)||pc(need)>2)continue;
   let Z=0n,U=0n;
   for(let i=0;i<E.length;i++)if((S&E[i])===E[i]){if(b1[i])U|=1n<<BigInt(i);else Z|=1n<<BigInt(i);}
   choices.push({S,M,B,need,full,Z,U,card:pc(S)});
  }
  const O=[];
  for(const a of choices)for(const b of choices){
   if((a.Z|b.Z)!==iz||(a.U&b.U))continue;
   const shared=a.S&b.S;
   const sh=h?pc(shared):0;
   if(h&&(sh>2||(shared&(a.full|b.full))||((a.need|b.need)&~shared)))continue;
   O.push({a,b,sh,c:a.card+b.card});
  }
  O.sort((a,b)=>b.c-a.c); if(!O.length){components.length=0;break}
  components.push(O);
 }
 if(!components.length){outItem.by.push({h,best:-1,nodes:0});continue;}
 components.sort((a,b)=>a.length-b.length);
 const suffix=Array(components.length+1).fill(0);
 for(let i=components.length-1;i>=0;i--)suffix[i]=suffix[i+1]+components[i][0].c;
 let nodes=0;const memo=components.map(()=>new Map()), future=Array(components.length+1).fill(0n);for(let i=components.length-1;i>=0;i--){future[i]=future[i+1];for(const o of components[i])future[i]|=o.a.M|o.b.M;}
 let best=h?-1:degree, pair=[0n,0n];
 function rec(i,c,S,T,F,J,shared,or){
  nodes++;
  if(c+suffix[i]+h<=best)return;
  if(i===components.length){
   if(h&&!shared)return;
   best=c+h;pair=[S,T];return;
  }
  let key=F&future[i],other=J&future[i];if(key>other&&or)[key,other]=[other,key];key=(key<<66n)|(other<<4n)|BigInt(shared*2+Number(or));const before=memo[i].get(key);if(before!==undefined&&before>=c)return;if(memo[i].size<150000)memo[i].set(key,c);
   if(i+2<components.length){let wsum=0;for(let z=i;z<components.length;z++){const next=components[z].find(o=>!(o.a.M&F)&&!(o.b.M&J)&&shared+o.sh<=2);if(!next)return;wsum+=next.c;}if(c+wsum+h<=best)return;}
  for(const o of components[i]){
   if(c+o.c+suffix[i+1]+h<=best)break;
   if(o.a.M&F||o.b.M&J||shared+o.sh>2)continue;
   if(!or&&o.a.S>o.b.S)continue;
   rec(i+1,c+o.c,S|o.a.M,T|o.b.M,F|o.a.B,J|o.b.B,shared+o.sh,or||o.a.S!==o.b.S);
  }
 }
 rec(0,0,0n,0n,0n,0n,0,false);
 const lists=pair.map(x=>present.filter(i=>m[i]&x));outItem.by.push({h,best,nodes,lists});
}
out.push(outItem);
}
return out;
}

function charts(A){
 const f=[], L=Array.from({length:27},()=>[]), S=new Set([0,1,2,3,6,7,10,11]), pairs=[], maps=[], P=[];
 for(let i=0;i<27;i++)for(let j=0;j<(S.has(i)?3:2);j++){L[i].push(f.length);f.push(i);}
 for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)pairs.push([i,j]);
 function perm(a){ if(a.length===6){P.push(a);return;}for(let i=0;i<6;i++)if(!a.includes(i))perm([...a,i]);}
 perm([]);
 const W=L.map(z=>L.map(w=>z.reduce((s,u)=>s+w.reduce((t,v)=>t+A[u][v],0),0)));
 for(const p of P)for(let sw=0;sw<2;sw++){
  const b=L.map((_,i)=>{if(i<12)return 6*((i/6|0)^sw)+p[i%6];
    const [x,y]=pairs[i-12].map(j=>p[j]).sort((a,b)=>a-b);
    return 12+pairs.findIndex(t=>t[0]===x&&t[1]===y);});
  if(b.some((x,i)=>L[x].length!==L[i].length||W[i].some((w,j)=>W[x][b[j]]!==w)))continue;
  maps.push(f.map((a,i)=>L[b[a]][L[a].indexOf(i)]));
 }
 const swap=f.map((a,i)=>{const j=L[a].indexOf(i);return j<2?L[a][1-j]:i;});
 maps.push(...maps.map(p=>p.map(i=>swap[i])));
 if(maps.length!==32||maps.some(p=>A.some((row,i)=>row.some((e,j)=>A[p[i]][p[j]]!==e))))throw Error("automorphism verification");
 const n=A.length,G=Array.from({length:n},()=>new Uint8Array(n)),all=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[i][j])for(let k=0;k<n;k++)if(A[i][k]&&A[j][k]){G[i][j]++;G[j][i]++}
 for(let v=0;v<n;v++)for(let w=v+1;w<n;w++){
  const Q=Array.from({length:n},()=>[]);
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(i!==v&&i!==w&&j!==v&&j!==w&&A[i][j]&&G[i][j]-A[v][i]*A[v][j]-A[w][i]*A[w][j]<2){Q[i].push(j);Q[j].push(i);}
  const U=new Set(Q.flatMap((z,i)=>z.length?[i]:[]));let biggest=0;
  while(U.size){const T=[U.values().next().value];U.delete(T[0]);for(const i of T)for(const j of Q[i])if(U.delete(j))T.push(j);biggest=Math.max(biggest,T.length);}
  if(biggest<=14)all.push([v,w]);
 }
 function select(list){
  const seen=new Set(),rep=[];
  for(const [v,w] of list){if(seen.has(n*v+w))continue;
   const orbit=new Set(maps.map(p=>n*Math.min(p[v],p[w])+Math.max(p[v],p[w])));
   for(const k of orbit)seen.add(k);rep.push([v,w,orbit.size]);
  }
  if(seen.size!==list.length)throw Error("not invariant");
  return rep;
 }
 return [select(all),select(all.filter(([v,w])=>f[v]===f[w]))];
}
const A=witness62(), [selected,same]=charts(A);
if(selected.length!==39||selected.reduce((s,r)=>s+r[2],0)!==401||same.length!==9||same.reduce((s,r)=>s+r[2],0)!==43)
 throw Error("orbit census");
if(twoHubs(A,selected).some(x=>x.by.some(y=>y.best>x.degree)))throw Error("a two-center gain exists");
const exact=twoHubsExact(A,same);
const sol=[30,31,31,31,-1,27,34,33,25];
if(exact.some((x,i)=>x.by[1].best!==sol[i]))throw Error("wrong mutual-edge optima");
for(const {v,w,by} of exact)if(by[1].best>=0){
 const B=A.map(x=>x.slice()), [S,T]=by[1].lists;
 for(let i=0;i<B.length;i++)if(i!==v&&i!==w){B[v][i]=B[i][v]=+S.includes(i);B[w][i]=B[i][w]=+T.includes(i);}
 B[v][w]=B[w][v]=1;
 for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++)if(B[i][j]){
   let d=0;for(let k=0;k<B.length;k++)d+=B[i][k]*B[j][k];
   if(d<1||d>2)throw Error("invalid optimal witness");
 }
}
console.log({selected,same,mutualEdgeOptima:sol});
```
