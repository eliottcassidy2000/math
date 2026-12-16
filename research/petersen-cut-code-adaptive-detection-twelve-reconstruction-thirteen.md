# Petersen cut queries: 12 to detect, 13 to reconstruct, 15 without feedback

Extend the [one-mark edge law](https://github.com/eliottcassidy2000/math/blob/d522c7c04ff956aad529ecac13fe5eb1b6d525f8/research/tournament-moore-cubic-star-reader-exact-adaptive-fault-budget.md) to arbitrary hidden subsets of vertices, up to global complement. An edge returns XOR of membership at its endpoints. There is at most one wrong answer, every edge can be queried at most once, and the complete graph underneath the queries is Petersen (10 vertices, 15 physical edges).

**Exact budgets:** 12 adaptive edge queries to distinguish the empty cut from any nonempty cut; 13 adaptive queries to reconstruct the whole subset up to complement; 15 in either fixed-bank problem. Thus the two adaptive tasks really differ once one lifts the hidden state from a singleton to a group. This is a geometric readout model, not a claim of those costs for the existing literal Collatz reads.

## Fixed banks and lower bounds

Any fixed bank missing an edge leaves one endpoint of degree at most two, and the cut of that singleton differs from null at most twice. One wrong reply can make them indistinguishable. All fifteen suffice: Petersen has edge connectivity three. To see the lower connectivity bound, take the smaller shore of a cut, with k<=5. A k<=4 induced subgraph is a forest by girth five; for k=5 it has at most five edges. In each case 3k minus twice its internal edge count is at least three.

Detection needs at least twelve adaptively by the contained null-versus-one-mark model. For reconstruction there are 2^9 distinct cuts. Under a depth-D adaptive strategy, pad early leaves arbitrarily to depth D with unused edges. For each cut its truthful transcript and its D transcripts with a lie on one selected query are all different: their first deviation from the truthful path occurs exactly at the chosen query number. Transcripts belonging to different cuts must be disjoint. Thus 2^D >= 512(D+1), which rules out D=12.

## Exact compact decision-replay certificates

For detection the truthful empty-cut history has at most one reported one. Once there are two ones, answer nonempty. For any queried mask Q with all-zero reports, one can stop precisely when every nonempty cut meets it at least twice. After a single positive on e, one can stop on the subsequent zero continuation exactly when Q is connected and e belongs to no cut meeting Q in at most two places. Indeed a cut meeting Q at zero has distance one from that report, and a cut containing e at one or two locations has distance zero or one; all other cuts have distance at least two. These conditions yield a finite dynamic program over masks, with a monotone extension cost after the lone positive. An optimal all-zero branch has 11 edges, listed by index below; the conditions verify that the longest positive branch costs no more than 12 total.

For full reconstruction, identify two partial transcripts differing by the restriction of a cut: XORing that cut with every candidate merely relabels the unknown and leaves edge costs and lie budgets unchanged. Reduce the report modulo the row space of the restricted cut code by elimination on the vertex star rows. At a given reduced state count the cuts agreeing exactly and those with one mismatch. The same transcript-count bound prunes infeasible remaining depths. The replay finds depth 13 and checks all 512 cuts with every single lie position or no lie, 7,168 executions; the deepest needs 13 reads. All queries are selected from unused physical edges.

```js
function cutGame(n,E, fullStats=false){const m=E.length,all=(1<<m)-1,cuts=[], pop=new Uint8Array(all+1);
for(let k=1;k<=all;k++)pop[k]=pop[k>>>1]+(k&1);
for(let V=1;V<(1<<(n-1));V++){let c=0;for(let i=0;i<m;i++){let [u,v]=E[i];if((V>>u^V>>v)&1)c|=1<<i;}cuts.push(c);}
const safeZero=new Uint8Array(all+1),bad=new Int32Array(all+1),def=new Uint8Array(all+1);
for(let Q=0;Q<=all;Q++){let a=0,b=0;for(let C of cuts){const I=C&Q,k=pop[I];if (!k){a=all;b=1;break;}if(k<=2)a|=I;if(k===1)b=1;}bad[Q]=a;safeZero[Q]=!b;def[Q]=pop[Q];}
const need=Array.from({length:m},()=>new Uint8Array(all+1));
for(let e=0;e<m;e++)for(let Q=all;Q>=0;Q--){const B=1<<e;if(!(Q&B))continue;if(!(bad[Q]&B))continue;let x=100;for(let R=all^Q;R;R&=R-1){const b=R&-R; x=Math.min(x,1+need[e][Q|b]);}need[e][Q]=x;}
const F=new Uint8Array(all+1), choice=new Int8Array(all+1);
for(let Q=all;Q>=0;Q--){if(safeZero[Q])continue;let x=100;for(let R=all^Q;R;R&=R-1){const b=R&-R,e=31-Math.clz32(b),q=Q|b,z=1+Math.max(F[q],need[e][q]);if(z<x){x=z;choice[Q]=e;}}F[Q]=x;}
let path=[],steps=[],Q=0;while(!safeZero[Q]&&F[Q]<100){const e=choice[Q];Q|=1<<e;path.push(e);steps.push(need[e][Q]);}
let min=100;for(let Q=0;Q<=all;Q++)if(safeZero[Q])min=Math.min(min,pop[Q]);
return {opt:F[0],minZero:min,path,steps,edges:fullStats?E:undefined};}

const p=[];for(let i=0;i<5;i++)p.push([i,(i+1)%5],[i,i+5],[i+5,(i+2)%5+5]);
const detection=cutGame(10,p);
if(detection.opt!==12||detection.minZero!==11)throw Error("detection");
console.log(detection);

function fullIdentify(n,E){const m=E.length,all=(1<<m)-1,pop=new Uint8Array(all+1),cuts=[],stars=new Int32Array(n);
for(let k=1;k<=all;k++)pop[k]=pop[k>>>1]+(k&1);
for(let i=0;i<m;i++){const [u,v]=E[i];stars[u]|=1<<i;stars[v]|=1<<i;}
for(let V=0;V<(1<<(n-1));V++){let c=0;for(let i=0;i<n-1;i++)if(V>>i&1)c^=stars[i];cuts.push(c);}
const basis=[],memo=new Map(),stats=new Map(),pick=new Map();let visit=0;
function reduce(Q,y){if(!basis[Q]){const piv=new Int32Array(m);for(let c of stars){let x=c&Q;while(x){let i=31-Math.clz32(x);if(piv[i])x^=piv[i];else{piv[i]=x;break;}}}basis[Q]=Array.from(piv).reverse().filter(Boolean);}
for(const x of basis[Q])if(y&(1<<(31-Math.clz32(x))))y^=x;return y;}
function f(Q,y,d){y=reduce(Q,y);const sk=(Q<<m)|y,key=sk*16+d;if(memo.has(key))return memo.get(key);let s=stats.get(sk);
if(!s){s=[0,0];for(const c of cuts){const h=pop[(c&Q)^y];if(h<=1)s[h]++;}stats.set(sk,s);}
if(s[0]+s[1]<=1)return true;if(!d||s[0]*(d+1)+s[1]>(1<<d))return false;visit++;
for(let R=all^Q;R;R&=R-1){const b=R&-R;if(f(Q|b,y,d-1)&&f(Q|b,y|b,d-1)){memo.set(key,true);pick.set(key,b);return true;}}
memo.set(key,false);return false;}
let opt=1;while(opt<=m&&!f(0,0,opt))opt++;let longest=0,tests=0;
for(const truth of cuts)for(let lie=-1;lie<opt;lie++){let Q=0,raw=0,d=opt,t=0;while(true){const y=reduce(Q,raw);const B=cuts.filter(c=>pop[(c&Q)^raw]<=1);if(B.length<=1){if(B[0]!==truth)throw Error("decode");break;}
const k=((Q<<m)|y)*16+d;const b=pick.get(k);if(!b)throw Error("missing");Q|=b;if(Boolean(truth&b)!==(t===lie))raw|=b;d--;t++;}longest=Math.max(longest,t);tests++;}
return {opt,visit,stats:stats.size,memo:memo.size,longest,tests};}
const pet=[];for(let i=0;i<5;i++)pet.push([i,(i+1)%5],[i,i+5],[i+5,(i+2)%5+5]);
console.log(fullIdentify(10,pet));
```

The difference between 12 and 13 is not an extra vertex direction. It comes from allowing the hidden marks to interact by XOR, so singletons no longer exhaust the possible cut signals.
