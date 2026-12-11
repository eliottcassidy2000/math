# The optimal thirteen-read affine layout costs 44 vertices in the clean mirror ledger

The [14-mark subcubic minimum](https://github.com/eliottcassidy2000/math/commit/45b77c17c001d45a2fc7b21544588ab0192a354d) prices marks but does not price the remaining spare slots. In the clean all-equality triangle/mirror realization with optional direct spare links, the exact physical minimum for the optimal thirteen affine reads is **44 vertices**. It is not 42 (full completion of a 14-mark board), and it improves the 48-vertex cubic diamond realization. This does not assert a bound for a different physical charging rule.

## The exact pricing and the witness

There are b cubic marks and s degree-two marks in the used support. The all-equality ledger is 3(b+s)+s before spare matches and decreases by two for each completed pair. On the full sixteen-word chart with defining form c=1, let α,β be the use forms of two spare marks. A direct optional link is permissible iff α+β=c. Otherwise the pair co-occurs on at least four chart words, so deleting three cannot avoid its chord. Consequently the optional matching separates into complementary-form pairs, with exact cardinality Σ min(count(α),count(α+c)) over pairs of forms. All this pricing agrees with the [previous optional-link model](kaczynski_blue_affine_thirteen_exact_optional_physical_price_20261211.md), but here the bank is not required to come from a full 31-read family.

Take the cubic core on eight vertices with the following ordered edges and cycle basis:

    edges 01 02 03 16 17 25 27 35 36 45 46 47
    fundamental cycle masks 83 166 269 1579 2611
    chart bitset 0x33cc33cc, retained bitset 0x33cc11c4
    zero-based edges subdivided once: 2, 3, 4, 5, 7, 10

Omit coefficient-vector indices 3,9,13. The complementary pairs of subdivision marks are on core edges (2,3) and (7,10), hence optionally join physical marks (8,9) and (12,13), numbering new marks in the listed order. Direct verification in the completed 14-mark graph gives all thirteen induced circuits, with exactly three minimum-weight words because this is a three-point puncture of the full affine rank-five chart. The ledger gives 3·14+6−4=44.

## Why 42 is impossible

By the cited mark minimum there are at least 14 used marks, and the physical cost is at least three times the number of marks. Thus only a 14-mark support can cost less than 44. Its number of degree-two marks is even because the number of cubic marks is even, so a saving below 44 would require **every** spare slot to be matched. The possibilities for the number b of cubic marks are 8,10,12,14: rank five requires b/2+1≥5. The b=14 case is excluded by the [exact cubic census](https://github.com/eliottcassidy2000/math/blob/ace5f605793f6e72cfcad21c031634a8f4e92d23/05-knowledge/results/kaczynski_blue_affine_thirteen_matching_seams_and_cubic_minimum_20261211.md).

For b=8, the rooted-labelled enumeration reproduces the 5,638 candidate cores and 1,552,596 passing chart/puncture trials of the earlier census. Exactly 2,112 trials have minimal subdivision count six, and among all minimal choices of direct edges in a parallel class, the maximum spare matching at that cost is two. For b=10 and b=12, the independent all-core replay below finds no cost below 44. The respective numbers of tested subdivision placements, placements with at least 13 eligible covering circuits before the affine test, and affine chart sightings are

    [[10,128106,36059,54],[12,62780,15950,32]].

The last count can include multiple sightings of the same chart on different placements; it is not an orbit census. The code checks existence of a retained thirteen-subset using all core edges whenever that test could improve the price.

To justify the search space, each edge of the used graph belongs to a read circuit, so there are no bridges. The used support is connected by the 14-mark argument. Suppressing degree-two paths yields a bridgeless loopless cubic multigraph: a loop at a cubic junction would force a bridge on its third edge. A pair of parallel edges can be suppressed by replacing its two endpoint junctions and their outgoing edges with one edge between the external neighbors; those neighbors cannot coincide in a bridgeless cubic core except in the two-vertex theta base. Thus simple cubic cores and expansions by such double-edge units generate every needed multigraph. Fingerprints only partition the isomorphism test; core equality is checked by exact adjacency multiplicities. If a core edge has two or more subdivision vertices, one can remove all but one without breaking any used circuit or parallel-edge simplicity. Removing an unnecessary slot can cost at most one spare match, saving at least two physical vertices. Hence multiplicities beyond one per edge cannot improve the optimal ledger.

For each guard placement a cycle-space vector gives an eligible circuit iff it is connected and every omitted core edge with both endpoints selected is guarded. On the affine test, 13 points in a coset of a four-space force every nonzero difference of that space to occur at least five times in unordered pairs. This safe filter does not require any of the omitted three to be connected or chord-free.

## Exact replay (JavaScript)

The simple BFS generator is from the cited cubic census, specialized here to the multigraph expansion. Both lower-bound passes and their exact expected outputs are below.

```js
function bfsCubic(n,emit){
 const A=Array.from({length:n},()=>new Int8Array(n)),E=[],d=Array(n).fill(3);
 function add(u,v){A[u][v]=A[v][u]=1;E.push([u,v]);d[u]--;d[v]--}
 function rm(u,v){A[u][v]=A[v][u]=0;E.pop();d[u]++;d[v]++}
 let count=0,stop=false;
 function go(u,next){
  while(u<next&&!d[u])u++;
  if(u>=next){if(next===n){count++;if(emit(E))stop=true;}return;}
  function finish(v){if(stop)return;const r=d[u];if(r<=n-next){for(let j=0;j<r;j++)add(u,next+j);go(u+1,next+r);for(let j=r-1;j>=0;j--)rm(u,next+j)}
    if(r>0)for(let j=v;j<next;j++)if(d[j]>0&&!A[u][j]){add(u,j);finish(j+1);rm(u,j);if(stop)return}
  }
  finish(u+1)
 }
 go(0,1);return count;
}
function extendedCubic(max,bfs){let pools={};function make(E,n){let A=Array.from({length:n},()=>new Uint8Array(n));for(let [a,b] of E){A[a][b]++;A[b][a]++;}const norm=xs=>{let u=[...new Set(xs)].sort();return xs.map(x=>u.indexOf(x));};
let seq=A.map((row,i)=>{let vis=new Set([i]),L=[i],W=[];while(L.length){W.push(L.length+":"+L.reduce((s,a)=>s+L.reduce((t,b)=>t+A[a][b],0),0));let Z=[];for(let a of L)for(let j=0;j<n;j++)if(A[a][j]&&!vis.has(j)){vis.add(j);Z.push(j);}L=Z;}return W.join(";")});
let colors=norm(seq), rounds=[seq.slice().sort().join("|")];for(let s=0;s<n;s++){let words=A.map((row,i)=>colors[i]+":"+Array.from(row).flatMap((v,j)=>v?[v+","+colors[j]]:[]).sort().join(";"));rounds.push(words.slice().sort().join("|"));let nc=norm(words);if(new Set(nc).size===new Set(colors).size){colors=nc;break;}colors=nc;}return {A,colors,key:rounds.join("#"),E:E.map(x=>x.slice())};}
function eq(U,V,n){let map=new Int16Array(n).fill(-1);function go(vis){if(vis===((1<<n)-1))return true;let a=-1,hi=-1;for(let i=0;i<n;i++)if(map[i]<0){let t=0;for(let j=0;j<n;j++)if(map[j]>=0&&U.A[i][j])t++;if(t>hi){hi=t;a=i;}}for(let b=0;b<n;b++)if(!(vis>>b&1)&&U.colors[a]===V.colors[b]){let ok=true;for(let j=0;j<n;j++)if(map[j]>=0&&U.A[a][j]!==V.A[b][map[j]]){ok=false;break;}if(ok){map[a]=b;if(go(vis|1<<b))return true;map[a]=-1;}}return false;}return go(0);}
for(let n=2;n<=max;n+=2){let m=new Map;function ins(E){let z=make(E,n),L=m.get(z.key);if(L&&L.some(w=>eq(z,w,n)))return false;if(!L)m.set(z.key,L=[]);L.push(z);return false;}
if(n===2)ins([[0,1],[0,1],[0,1]]);else {bfs(n,ins);for(let E of pools[n-2])for(let i=0;i<E.length;i++){let [a,b]=E[i];let u=n-2,v=n-1;ins([...E.slice(0,i),...E.slice(i+1),[a,u],[u,v],[u,v],[v,b]]);}}
pools[n]=[...m.values()].flat().map(w=>w.E);
}return pools;}
function census(){const pc=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24};const bit=x=>31-Math.clz32(x&-x);let charts=[];for(let b=1;b<32;b++){let C=0;for(let s=0;s<32;s++)if(pc(s&b)%2)C|=1<<s;charts.push(C);}
let n=8,adj=Array.from({length:n},()=>Array(n).fill(0)),deg=Array(n).fill(3),gen=0,pass=0,best=99,wit,H={};function process(){gen++;let es=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let j=0;j<adj[a][b];j++)es.push([a,b]);
let P=Array.from({length:n},(_,i)=>i),F=x=>P[x]===x?x:P[x]=F(P[x]),tree=Array.from({length:n},()=>[]),extra=[],inc=Array(n).fill(0);
for(let [i,[a,b]] of es.entries()){inc[a]|=1<<i;inc[b]|=1<<i;if(F(a)===F(b))extra.push(i);else{P[F(a)]=F(b);tree[a].push([b,i]);tree[b].push([a,i]);}}if(extra.length!==5)return;
function route(a,b,p){if(a===b)return 0;for(let [c,i] of tree[a])if(c!==p){let q=route(c,b,a);if(q!==-1)return q|(1<<i);}return -1;}
let basis=extra.map(i=>(1<<i)|route(...es[i],-1));if(basis.reduce((a,b)=>a|b,0)!==4095)return;
let masks=Array(32).fill(0),good=0,uses=Array(12).fill(0),chord=Array(12).fill(0);
for(let s=1;s<32;s++){let m=masks[s]=masks[s&(s-1)]^basis[bit(s)],pending=m&-m,covered=pending;while(pending){let [a,b]=es[bit(pending)];pending&=pending-1;let q=(inc[a]|inc[b])&m&~covered;pending|=q;covered|=q;}if(covered!==m)continue;good|=1<<s;for(let [i,[a,b]] of es.entries())if(m>>i&1)uses[i]|=1<<s;else if((inc[a]&m)&&(inc[b]&m))chord[i]|=1<<s;}
if(pc(good)<13)return;
let groups=[];for(let i=0;i<12;){let j=i+1;while(j<12&&es[j][0]===es[i][0]&&es[j][1]===es[i][1])j++;groups.push(Array.from({length:j-i},(_,k)=>i+k));i=j;}
for(let C of charts){let bad=C&~good,need=3-pc(bad);if(need<0)continue;let keep=C&good;function price(D){if(uses.some(x=>!(x&D)))return;pass++;let options=groups.map(es=>{let allowed=es.filter(i=>!(chord[i]&D));return allowed.length?allowed:[-1]});let sub=12-options.filter(o=>o[0]>=0).length;H[sub]=(H[sub]??0)+1;if(24+3*sub>best)return;
let fullUse=Array(12).fill(0);for(let s=C;s;s&=s-1){let m=masks[bit(s)],x=1<<bit(s);for(let mm=m;mm;mm&=mm-1)fullUse[bit(mm)]|=x;}
function cost(i,mask){if(i<groups.length){for(let k of options[i])cost(i+1,k<0?mask:mask|1<<k);return;}let ct=new Map();for(let e=0;e<12;e++)if(!(mask>>e&1))ct.set(fullUse[e],(ct.get(fullUse[e])??0)+1);let M=0;for(let [x,c] of ct)M+=Math.min(c,ct.get(x^C)??0);M/=2;let val=24+4*sub-2*M;if(val<best){best=val;wit={es,basis,C:C>>>0,D:D>>>0,sub,M,subEdges:Array.from({length:12},(_,i)=>i).filter(e=>!(mask>>e&1)),fullUse:fullUse.map(x=>x>>>0)};}}
cost(0,0);
}
function omit(S,D,k){if(!k){price(D);return;}for(;pc(S)>=k;S&=S-1){let x=S&-S;omit(S^x,D^x,k-1);}}omit(keep,keep,need);
}}
function fill(a,b,need){if(!need){run(a+1);return;}if(b===n)return;let cap=Math.min(deg[b],need);for(let i=0;i<=cap;i++){adj[a][b]=i;deg[b]-=i;fill(a,b+1,need-i);deg[b]+=i;}adj[a][b]=0;}
function run(a){if(a===n){process();return;}fill(a,a+1,deg[a]);}
for(let row of [[1,1,1],[2,1],[3]]){deg.fill(3);for(let i=0;i<row.length;i++){adj[0][i+1]=row[i];deg[i+1]-=row[i];}run(1);for(let i=0;i<row.length;i++)adj[0][i+1]=0;}
return {gen,pass,H,best,wit};}
function higher(pools){const pc=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return ((x+(x>>>4)&0xf0f0f0f)*0x01010101)>>>24};const bit=x=>31-Math.clz32(x&-x);let stats=[],best=44,win=null;
for(let b of [10,12]){let tested=0,has13=0,spans=0;for(let E of pools[b]){let P=Array.from({length:b},(_,i)=>i),F=x=>P[x]===x?x:P[x]=F(P[x]),at=Array.from({length:b},()=>[]),inc=Array(b).fill(0),ex=[];
for(let [i,[u,v]] of E.entries()){inc[u]|=1<<i;inc[v]|=1<<i;if(F(u)===F(v))ex.push(i);else{P[F(u)]=F(v);at[u].push([v,i]);at[v].push([u,i]);}}
function route(a,b,p){if(a===b)return 0;for(let [c,i] of at[a])if(c!==p){let q=route(c,b,a);if(q!==-1)return q|1<<i;}return -1;}
let basis=ex.map(i=>(1<<i)|route(...E[i],-1)),all=(1<<E.length)-1;if(basis.reduce((a,b)=>a|b,0)!==all)continue;
let masks=Array(1<<ex.length).fill(0),cycles=[],ch=[];
for(let s=1;s<masks.length;s++){let m=masks[s]=masks[s&(s-1)]^basis[bit(s)],todo=m&-m,V=todo;while(todo){let [u,v]=E[bit(todo)];todo&=todo-1;let x=(inc[u]|inc[v])&m&~V;V|=x;todo|=x;}if(V!==m)continue;let c=0;for(let i=0;i<E.length;i++)if(!(m>>i&1)&&(inc[E[i][0]]&m)&&(inc[E[i][1]]&m))c|=1<<i;cycles.push(s);ch.push(c);}
let g={};E.forEach(([u,v],i)=>{let k=[Math.min(u,v),Math.max(u,v)].join(",");(g[k]??=[]).push(i);});let parallel=Object.values(g).filter(a=>a.length>=2).map(a=>a.reduce((z,i)=>z|1<<i,0));
function examine(G,s){tested++;if(parallel.some(x=>pc(x&~G)>1))return;
let C=cycles.filter((x,i)=>(ch[i]&~G)===0);if(C.length<13)return;let U=C.reduce((a,i)=>a|masks[i],0);if(U!==all)return;has13++;
let differences=new Uint8Array(masks.length);for(let i=0;i<C.length;i++)for(let j=0;j<i;j++)differences[C[i]^C[j]]++;
function spaces(H,lo){if(H.length===16){let co=new Map;let rep=Array(masks.length).fill(-1);for(let x of C){if(H.includes(x))continue;let y=rep[x];if(y<0){y=Math.min(...H.map(h=>h^x));for(let h of H)rep[h^x]=y;}if(!co.has(y))co.set(y,[]);co.get(y).push(x);}
for(let [base,A] of co)if(A.length>=13){spans++;let chart=H.map(h=>h^base),es=[];for(let q=G;q;q&=q-1)es.push(bit(q));let signs=es.map(i=>chart.reduce((a,x,j)=>a|((masks[x]>>i&1)<<j),0)),count=new Map;signs.forEach(x=>count.set(x,(count.get(x)??0)+1));let m=0;for(let [x,k] of count)m+=Math.min(k,count.get(x^65535)??0);m/=2;let val=3*b+4*s-2*m;if(val>=best)continue;
function select(j,L){if(L.length===13){if(L.reduce((a,x)=>a|masks[x],0)!==all)return false;best=val;win={b,E:E.map(x=>x.slice()),G,L:L.slice(),chart,m,val};return true;}for(let h=j;h<=A.length-(13-L.length);h++){L.push(A[h]);if(select(h+1,L))return true;L.pop();}return false;}
select(0,[]);}
return;}
for(let x=lo;x<masks.length;x++){if(H.some(u=>differences[u^x]<5||(u^x)<x))continue;spaces(H.concat(H.map(u=>u^x)),x+1);}}
spaces([0],1);}
function select(j,G,k,s){if(!k){examine(G,s);return;}for(let i=j;i<=E.length-k;i++)select(i+1,G|1<<i,k-1,s);}
for(let s=0;s<=14-b;s++)select(0,0,s,s);
}stats.push([b,tested,has13,spans]);}return {best,win,stats};}
const small=census(), higherCheck=higher(extendedCubic(12,bfsCubic));
if(small.gen!==5638 || small.pass!==1552596 || small.H[6]!==2112 || small.best!==44) throw Error("eight-core check");
if(higherCheck.best!==44 || JSON.stringify(higherCheck.stats)!==JSON.stringify([[10,128106,36059,54],[12,62780,15950,32]])) throw Error("larger-core check");
console.log(JSON.stringify({small,higherCheck}));
```
