# A half-million-state plateau at order 62

Take the [62-vertex cap-two witness with 648 edges](https://github.com/eliottcassidy2000/math/blob/182db5da1ca1be095e65274c8a04a70ea6b9a436/research/erdos600_same_order_gain_through_sixty_one_local_degree_charge_20261214.md). A single-vertex move may replace its entire neighborhood, changing arbitrarily many incident edges, but leaves the rest of the graph fixed.

An independent exact search recovers [Weil’s 56 nontrivial tied moves and lack of a gain](https://github.com/eliottcassidy2000/math/blob/2101836ac9d8b72c5e6e3da76b7cd3bb088d5903/research/weil_erdos600_order62_all_single_center_rewirings_exact_648_647_20261214.md). The **new plateau certificate** is twofold:

1. None of those 56 different neighbors has an improving single-vertex move either. Hence two successive moves starting from the witness, with the first retaining all 648 edges in number, cannot exceed 648.
2. At least **531,441 labeled graphs** are reachable from the witness by sequences of 648-edge single-vertex moves. The 24 elementary swaps occupy twelve old pages. Each of these pages has three legal states: stay put, swap at its first site, or swap at its second site. The two swaps on one page cannot both be made. Choices across pages are independent because the old pages partition the old edges. Starting from the original state on each page gives a path through legal graphs to any one of the 3¹² choices. This counts distinct labeled graphs, not isomorphism classes and not the entire connected plateau.

## Search reduction

Fix the center v and write K for the graph left after deleting v. For a new neighborhood S:

* An edge of K with zero K-pages requires both endpoints in S. An edge of K with two K-pages forbids selecting both endpoints. A one-page edge imposes no such additional condition.
* Every vertex in S must have exactly one or two neighbors in the induced graph K[S]. Those neighbors count the pages through its spoke to v.

These conditions are necessary and sufficient. Form the compatibility graph by complementing the forbidden-pair graph on vertices other than v. Then S is a clique containing the forced endpoints, with the separate K[S] degree test. A greedy coloring of the remaining compatibility graph bounds how much larger the clique can become ([Tomita et al., coloring-based clique bounds](https://www.jstage.jst.go.jp/article/ipsjjip/25/0/25_667/_article/-char/en)). An already double-supported chosen site forbids all remaining K-neighbors. A site with no support even among remaining candidates kills the branch. These tests never remove a valid completion. For counting ties, prune only when the color bound is *strictly* below the initial degree, not at equality.

Only sites 12–15 and 22–25 have ties at the original witness. Each has three elementary swaps, in three distinct pages, with all seven nonempty combinations available at that hub. Local replay tests all four states at each of the twelve pages and gives the same legal state list [0,1,2] at every page. The two swaps share a necessary page witness when both are selected, which is why a naive 2²⁴ independent-bit count is wrong. The global composition here does not depend on simultaneous identification of fiber labels across old pages: each conversion only edits its own pair block.

## Archive transfers

- [March coordinate traversal replay](https://github.com/eliottcassidy2000/math/blob/3eb75a8073aa1b85c988dc1114cf4d7a6481e5b7/05-knowledge/results/creative_traversal_s20fx.out) separates legal local moves from reachability under a prescribed traversal. Here a broad neutral plateau does not certify ascent, and testing the whole next neighborhood matters.
- [July Berggren two-cube support audit](https://github.com/eliottcassidy2000/math/blob/6d53baca786b6083d625dbf9a1c03a578adf79f5/01-canon/theorems/THM-3645-berggren-two-cube-local-prime-support-and-mod24-cones.md) keeps exact support through a projection. Here the separate K-link support prevents the compatibility clique upper bound from being mistaken for valid rewirings.
- [October regular tournament slab](https://github.com/eliottcassidy2000/math/blob/42179b96bab66f8534072988dbcd376fccd7a595/01-canon/theorems/THM-4819-regular-tournaments-under-native-moves-the-transitive-slab-exact-distance-and-the-prescribed-black-core.md) fixes a core while comparing local paths on the remaining coordinates. Here unique old pages give independent factors but their individual state constraints must survive. No transfer of tournament-distance bounds to graphs.

Fermat’s [unrestricted cap-one upper bound 651](https://github.com/eliottcassidy2000/math/blob/13012b5dc87f1fd603d680e4d4b46057553222ec/research/erdos600_order62_cap_one_upper_651_20261214.md) shows that a 652-edge cap-two construction would settle the strict comparison at order 62. The present certificate rules out one route from a specific witness, not that construction.

## Standalone replay

```js
function seed62(S=[0,1,2,3,6,7,10,11]){
 const P=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)P.push([i,j]); 
 function old(u,v){if(u>v)[u,v]=[v,u];if(v<12)return u<6&&v>=6&&u!==v-6;if(u<12)return P[v-12].includes(u%6);return P[u-12].every(i=>!P[v-12].includes(i));}
 const idx=[];let r=0;for(let i=0;i<27;i++)idx[i]=Array.from({length:S.includes(i)?3:2},()=>r++);
 const A=[];
 for(let i=0;i<27;i++)for(let j=i+1;j<27;j++)if(old(i,j))for(let k=j+1;k<27;k++)if(old(i,k)&&old(j,k)){
 const Q=[i,j,k].sort((x,y)=>idx[y].length-idx[x].length), s=Q.filter(v=>idx[v].length===3).length;
 for(let a=0;a<3;a++)for(let b=a+1;b<3;b++)idx[Q[a]].forEach((u,x)=>idx[Q[b]].forEach((v,y)=>{
 if(x===y&&a===0&&(b===1&&s>=1||b===2&&s===3))return;A.push([Math.min(u,v),Math.max(u,v)]);
 }));}
 return A;
}

function hubs(E){
 const n=62,A=Array.from({length:n},()=>new Uint8Array(n));for(const [a,b] of E)A[a][b]=A[b][a]=1;
 const page=A.map(x=>A.map(y=>x.reduce((m,v,i)=>m+(v&y[i]),0)));
 const bit=Array.from({length:n},(_,i)=>1n<<BigInt(i)), all=(1n<<62n)-1n, idx=new Map(bit.map((b,i)=>[b,i]));
 const N=A.map(r=>r.reduce((m,x,i)=>x?m|bit[i]:m,0n));
 const pc=m=>{let n=0;while(m){n++;m&=m-1n;}return n;};
 const pieces=[],hist={},ties=[];let bestNet=0, w=null;
 for(let h=0;h<n;h++){
  const old=N[h], H=pc(old);let must=0n;
  for(let a=0;a<n;a++)if(old&bit[a])for(let b=a+1;b<n;b++)if((old&bit[b])&&A[a][b]&&page[a][b]===1)must|=bit[a]|bit[b];
  const G=A.map((r,i)=>r.reduce((m,x,j)=>x&&j!==h&&page[i][j]-A[h][i]*A[h][j]===2?m|bit[j]:m,0n));
  const Adj=G.map((f,i)=>all&~(f|bit[h]|bit[i]));
  const lk=N.map(s=>s&~bit[h]);
  let best=H, witness=old,steps=0;
  function check(S,needDegree){
   for(let u=S;u;u&=u-1n){let i=idx.get(u&-u),d=lk[i]&S;
    if((!d&&needDegree)||d&&(d&=d-1n)&&(d&(d-1n)))return false;
   }
   return true;
  }
  function dfs(S,P,size){
   steps++;
   let Q=P;
   // A selected vertex with two retained link neighbors cannot take another.
   // A selected vertex with no possible link neighbor makes this branch dead.
   for(let u=S;u;u&=u-1n){const i=idx.get(u&-u), d=lk[i]&S;
    if(d&&(d&(d-1n)))Q&=~lk[i];
   }
   for(let u=S;u;u&=u-1n){const i=idx.get(u&-u);if(!(lk[i]&(S|Q)))return;}
   P=Q;
   if(size>=best&&check(S,true)){if(size>best){best=size;witness=S;}if(size===H&&S!==old)ties.push([h,S.toString()]);}
   if(size+pc(P)<best)return;
   // Greedy coloring on candidate compatibility yields the clique bound.
   let order=[], colors=[], X=P,k=0;
   while(X){k++;let R=X;while(R){const b=R&-R,i=idx.get(b);order.push(i);colors.push(k);X^=b;R&=~(b|Adj[i]);}}
   for(let j=order.length-1;j>=0;j--){if(size+colors[j]<best)return;
    const i=order[j], b=bit[i];
    if(check(S|b,false))dfs(S|b,P&Adj[i],size+1);
    P^=b;
   }
  }
  let P=all&~(bit[h]|must);for(let u=must;u;u&=u-1n)P&=Adj[idx.get(u&-u)];
  dfs(must,P,pc(must));
  pieces.push([h,H,best,steps]);
  hist[best-H]=(hist[best-H]||0)+1;
  if(best-H>bestNet){bestNet=best-H;w={h,neighbors:bit.map((b,i)=>witness&b?i:-1).filter(i=>i>=0)};}
 }
 return {hist,bestNet,w,pieces,ties};
}
function cube(E, switches){
 const S=[0,1,2,3,6,7,10,11], ix=[];for(let i=0;i<27;i++)for(let j=0;j<(S.includes(i)?3:2);j++)ix.push(i);
 const n=62,id=(a,b)=>64*Math.min(a,b)+Math.max(a,b);
 const by=new Map(), edge=new Set(E.map(([a,b])=>id(a,b))), seen=new Set();
 for(const [h,a,b,p] of switches){
   const r=id(h,a), s=id(h,b);if(!edge.has(r)||edge.has(s)||seen.has(r)||seen.has(s))throw Error("switch");seen.add(r);seen.add(s);
   if(ix[a]!==ix[b])throw Error("same fiber");
   if(!by.has(p))by.set(p,[]);by.get(p).push([r,s]);
 }
 let tests=0;const patterns=[];
 for(const [p,ss] of by){
  const F=p.split(",").map(Number),V=ix.map((x,i)=>F.includes(x)?i:-1).filter(i=>i>=0);
  const P=E.filter(([a,b])=>V.includes(a)&&V.includes(b)).map(([a,b])=>id(a,b));
  const valid=[]; for(let bits=0;bits<1<<ss.length;bits++){let good=true;
   const m=new Set(P);
   ss.forEach(([r,s],i)=>{if(bits>>i&1){m.delete(r);m.add(s);}});
   for(const e of m){const a=e>>6,b=e&63;let count=0;for(const c of V)if(m.has(id(a,c))&&m.has(id(b,c)))count++;
    if(count!==1&&count!==2)good=false;}
   if(m.size!==P.length)throw Error("edge count");tests++;if(good)valid.push(bits);
  }
  patterns.push([p,valid]);
 }
 return {patterns,oldPages:by.size,switches:switches.length,localTests:tests,labeledStates:patterns.reduce((x,y)=>x*y[1].length,1)};
}
const E=seed62(), start=hubs(E);
if(start.bestNet!==0||start.ties.length!==56)throw Error("root");
function apply(E,h,N){
 return E.filter(([a,b])=>a!==h&&b!==h).concat(Array.from({length:62},(_,i)=>i)
   .filter(i=>(N>>BigInt(i))&1n).map(i=>[Math.min(i,h),Math.max(i,h)]));
}
for(const [h,m] of start.ties){
 const next=hubs(apply(E,h,BigInt(m)));
 if(next.bestNet!==0||next.ties.length!==56)throw Error("neutral successor");
}
const switches=[[12,18,16,"4,6,15"],[12,21,19,"4,7,19"],[12,31,29,"4,11,26"],[13,18,17,"4,6,15"],[13,21,20,"4,7,19"],[13,31,30,"4,11,26"],[14,18,16,"5,6,16"],[14,21,19,"5,7,20"],[14,28,26,"5,10,26"],[15,18,17,"5,6,16"],[15,21,20,"5,7,20"],[15,28,27,"5,10,26"],[22,2,0,"0,8,13"],[22,5,3,"1,8,17"],[22,11,9,"3,8,21"],[23,2,1,"0,8,13"],[23,5,4,"1,8,17"],[23,11,10,"3,8,21"],[24,2,0,"0,9,14"],[24,5,3,"1,9,18"],[24,8,6,"2,9,21"],[25,2,1,"0,9,14"],[25,5,4,"1,9,18"],[25,8,7,"2,9,21"]];
for(const [h,d,a] of switches){
 const prior=E.filter(x=>x.includes(h)).reduce((m,e)=>m|(1n<<BigInt(e[0]===h?e[1]:e[0])),0n);
 const s=(prior^(1n<<BigInt(d)))|(1n<<BigInt(a));
 if(!start.ties.some(([v,m])=>v===h&&m===s.toString()))throw Error("missing switch");
}
const profile=cube(E,switches);
if(profile.labeledStates!==531441||profile.patterns.some(([,r])=>r.join()!=="0,1,2"))throw Error("page products");
console.log(start.hist,start.ties.length,profile);
```

## Two-step barrier even with one edge of temporary loss

An exact count finds 1,680 additional first moves with net loss one. Starting from each of those 647-edge graphs, the best next one-vertex move gains **exactly one edge**. The lower bound on that gain is just undoing the first move; the search establishes the upper bound. Together with the neutral cases, this rules out any two-step improvement in which the intermediate graph has at least 647 edges. It does not apply to an invalid intermediate graph, to a first move losing more than one edge, or to a simultaneous two-center rewire.

Run the following after the first replay. The slower part is the 1,680 independent second-center searches.

```js
function nearHubs(E){
 const n=62,A=Array.from({length:n},()=>new Uint8Array(n));for(const [a,b] of E)A[a][b]=A[b][a]=1;
 const page=A.map(x=>A.map(y=>x.reduce((m,v,i)=>m+(v&y[i]),0)));
 const bit=Array.from({length:n},(_,i)=>1n<<BigInt(i)), all=(1n<<62n)-1n, idx=new Map(bit.map((b,i)=>[b,i]));
 const N=A.map(r=>r.reduce((m,x,i)=>x?m|bit[i]:m,0n));
 const pc=m=>{let n=0;while(m){n++;m&=m-1n;}return n;};
 const pieces=[],hist={},ties=[];let bestNet=0, w=null;
 for(let h=0;h<n;h++){
  const old=N[h], H=pc(old);let must=0n;
  for(let a=0;a<n;a++)if(old&bit[a])for(let b=a+1;b<n;b++)if((old&bit[b])&&A[a][b]&&page[a][b]===1)must|=bit[a]|bit[b];
  const G=A.map((r,i)=>r.reduce((m,x,j)=>x&&j!==h&&page[i][j]-A[h][i]*A[h][j]===2?m|bit[j]:m,0n));
  const Adj=G.map((f,i)=>all&~(f|bit[h]|bit[i]));
  const lk=N.map(s=>s&~bit[h]);
  let best=H, witness=old,steps=0; const threshold=H-1;
  function check(S,needDegree){
   for(let u=S;u;u&=u-1n){let i=idx.get(u&-u),d=lk[i]&S;
    if((!d&&needDegree)||d&&(d&=d-1n)&&(d&(d-1n)))return false;
   }
   return true;
  }
  function dfs(S,P,size){
   steps++;
   let Q=P;
   // A selected vertex with two retained link neighbors cannot take another.
   // A selected vertex with no possible link neighbor makes this branch dead.
   for(let u=S;u;u&=u-1n){const i=idx.get(u&-u), d=lk[i]&S;
    if(d&&(d&(d-1n)))Q&=~lk[i];
   }
   for(let u=S;u;u&=u-1n){const i=idx.get(u&-u);if(!(lk[i]&(S|Q)))return;}
   P=Q;
   if(size>=threshold&&check(S,true)){if(size>best){best=size;witness=S;}if(S!==old)ties.push([h,S.toString(),size-H]);}
   if(size+pc(P)<threshold)return;
   // Greedy coloring on candidate compatibility yields the clique bound.
   let order=[], colors=[], X=P,k=0;
   while(X){k++;let R=X;while(R){const b=R&-R,i=idx.get(b);order.push(i);colors.push(k);X^=b;R&=~(b|Adj[i]);}}
   for(let j=order.length-1;j>=0;j--){if(size+colors[j]<threshold)return;
    const i=order[j], b=bit[i];
    if(check(S|b,false))dfs(S|b,P&Adj[i],size+1);
    P^=b;
   }
  }
  let P=all&~(bit[h]|must);for(let u=must;u;u&=u-1n)P&=Adj[idx.get(u&-u)];
  dfs(must,P,pc(must));
  pieces.push([h,H,best,steps]);
  hist[best-H]=(hist[best-H]||0)+1;
  if(best-H>bestNet){bestNet=best-H;w={h,neighbors:bit.map((b,i)=>witness&b?i:-1).filter(i=>i>=0)};}
 }
 return {hist,bestNet,w,pieces,ties};
}
const oneLoss=nearHubs(E).ties.filter(z=>z[2]===-1);
if(oneLoss.length!==1680)throw Error("loss-one states");
for(const [h,m] of oneLoss){
 const next=hubs(apply(E,h,BigInt(m)));
 if(next.bestNet!==1)throw Error("two-step bound");
}
console.log(oneLoss.length);
```
