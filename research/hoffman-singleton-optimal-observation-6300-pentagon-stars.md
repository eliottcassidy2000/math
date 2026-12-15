# The 6,300 optimal Hoffman–Singleton observation banks are pentagon stars

The [24-read optimum](https://github.com/eliottcassidy2000/math/blob/62251a5dee350f563cc9ea2818bce1aaa83332f1/research/ramanujan_hoffman_singleton_exact_twenty_four_observed_reads.md) determines the size, but not the shape, of an optimal bank. The exhaustive weighted orbit scan below gives **6,300 labeled optimal fixed banks**. Every induced 26-site remainder has the same abstract structure: five vertex-disjoint pentagons and one extra hub, joined by one bridge to each pentagon. This also describes the complement of the queried set on the all-unchanged worst-case transcript of any optimal observer that never repeats a read. It does not count adaptive strategies. This is the abstract guard, not the sextic or the hypothetical degree-57 graph.

| Larger-shore + smaller-shore survivor sizes | Labeled remainders in the displayed orientation | Intact pentagons from named shore rows |
|---|---:|---|
|25+1|25|five on the larger shore|
|16+10|1,250|none|
|15+11|1,875|none|

Every unlisted split has zero (including 13+13). Each listed row doubles by the verified shore swap, yielding 6,300. Thus 6,250 optimal fixed banks do not arise from the given whole-shore chart, even though their induced abstract graphs are the same. Fermat's [full-row restriction](https://github.com/eliottcassidy2000/math/blob/c4e5bdf241542ae3c75e56a9d9588e39cee53577/research/fermat-hoffman-singleton-exact-24-and-full-row-extremizers.md) explains why one should look for mixed pentagons.

For instance keep sites 1, 3, 4, 6, 8, 9, 11, 13, 14, 16, 18, 19, 20, 21, 22, 24, 25, 27, 32, 33, 36, 37, 40, 41, 45, 49 in the standard labels P(a,b)=5a+b, Q(c,d)=25+5c+d. The hub is 24, and the five pentagons in cyclic order are (1,36,9,8,41), (3,4,49,11,33), (6,32,19,18,45), (13,14,40,16,37), (20,21,22,27,25). No cycle can traverse a bridge, so this is an explicit mixed-shore safe remainder without relying on the census.

## Counting proof and replay

Choose a deletion mask on P and let z be its size. There are z+1 survivors on Q, so up to the shore swap z=0,...,12. Use the same 1,000 edge-verified affine maps as the exact 27-site exclusion, reading the P masks in increasing combination order. The action partitions P masks into orbits. For each new P representative, record the number of distinct images rather than dividing by 1,000; each of its Q survivor choices has exactly this multiplicity in the two-shore labeled count. No Q charts are merged within a representative.

Project each surviving hexagon support to Q. For size two it excludes a pair, for size three it excludes a triple using the precomputed next-neighbor mask, and for larger sizes it is checked exactly upon adding the largest of its vertices. A branch is pruned only upon containing a full forbidden support or when it has too few sites left to finish. Chordless path search then excludes every induced cycle of length divisible by three through length 26. Appending to a chordless path either sees precisely the endpoint, or sees that endpoint and the initial vertex and closes; any other earlier adjacency cannot occur in a chordless extension. Separately, the replay checks each accepted bank for its unique degree-five hub and verifies that deleting it leaves five connected 2-regular graphs of order five, each with precisely one edge to the hub. In every split even the 12-cycle cutoff gave the same successful final count.

Three archive mechanisms: [transvection circuits](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ramanujan-transvection-circuit-proper-restrictions.md) motivated not replacing full support by pair compatibility; a [center-retaining transversal](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/center-retaining-transversal-blocker-toll.md) motivated identifying the unique hub before comparing the occupations; and the [rank-one square-sum frame](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/inert-square-sum-rank-one-frame-orientation.md) motivated distinguishing an unmarked abstract shape from its physical placement. The transfer here is a proof-search mechanism, not a statement about prime dynamics.

```js

const n=50,M=(1<<25)-1,mod=x=>(x%5+5)%5,adj=Array.from({length:50},()=>[0,0]),V=Array.from({length:50},()=>[]);
const add=(i,j)=>{if(V[i].includes(j))return;V[i].push(j);V[j].push(i);adj[i][j>=25?1:0]|=1<<(j%25);adj[j][i>=25?1:0]|=1<<(i%25);};
for(let a=0;a<5;a++)for(let b=0;b<5;b++){add(5*a+b,5*a+(b+1)%5);add(25+5*a+b,25+5*a+(b+2)%5);for(let c=0;c<5;c++)add(5*a+b,25+5*c+(b+a*c)%5);}
const idx=x=>31-Math.clz32(x),pop=x=>{x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24};
const cyc=new Map();for(let s=0;s<n;s++){function walk(v,d,p,q,f){if(d===6){if(f<v&&V[v].includes(s)){if(!cyc.has(q))cyc.set(q,new Set());cyc.get(q).add(p);}return}for(const u of V[v])if(u>s&&(u<25?!(p&(1<<u)):!(q&(1<<(u-25)))))walk(u,d+1,p|(u<25?1<<u:0),q|(u>=25?1<<(u-25):0),d===1?u:f);}walk(s,1,s<25?1<<s:0,s>=25?1<<(s-25):0,-1);}
const cuts=[...cyc].map(([q,set])=>[q,[...set],Array.from({length:25},(_,i)=>i).filter(i=>q&(1<<i))]);if(cuts.reduce((s,x)=>s+x[1].length,0)!==5250)throw Error("cycle census");
const maps=[];for(let u=1;u<=4;u++)for(const t of [1,4])for(let v=0;v<5;v++)for(let x=0;x<5;x++)for(let b0=0;b0<5;b0++){
const w=[1,2,3,4].find(w=>mod(w*u)===t),f=Array.from({length:50},(_,i)=>{let a=(i%25/5)|0,b=i%5;return i<25?5*mod(u*a+v)+mod(t*b-u*x*a+b0):25+5*mod(w*a+x)+mod(t*b+v*w*a+b0+v*x);});
if(V.some((vs,i)=>vs.some(j=>!V[f[i]].includes(f[j]))))throw Error("not automorphism");
let K=new Uint32Array(160);for(let i=0;i<5;i++)for(let a=1;a<32;a++){let b=a&-a;K[32*i+a]=K[32*i+a-b]|1<<f[5*i+idx(b)];}maps.push(K);
}
let seen=new Uint8Array(1<<25);
function mark(p){let n=0;for(const K of maps){const q=K[p&31]|K[32+(p>>>5&31)]|K[64+(p>>>10&31)]|K[96+(p>>>15&31)]|K[128+(p>>>20)];if(!seen[q]){seen[q]=1;n++;}}return n;}
function bad(P,Q,limit){const R=[P,Q];for(let s=0;s<50;s++){const h=s>=25?1:0,b=1<<(s%25);if(!(R[h]&b))continue;const SP=h?0:b,SQ=h?b:0;
function go(v,d,p,q){if(d>=limit)return false;const vh=v>=25?1:0,vb=1<<(v%25);for(const u of V[v])if(u>s){let uh=u>=25?1:0,ub=1<<(u%25);if(!((R[uh]&~(uh?q:p))&ub))continue;const a=(adj[u][0]&p)&~(vh?0:vb), b=(adj[u][1]&q)&~(vh?vb:0);if(a===SP&&b===SQ&&d>=5&&(d+1)%3===0)return true;if(!(a|b)&&go(u,d+1,p|(uh?0:ub),q|(uh?ub:0)))return true;}return false;}
if(go(s,1,SP,SQ))return true;}return false;}
function starPent(P,Q){const all=Array.from({length:50},(_,i)=>i).filter(i=>(i<25?P:Q)&(1<<(i%25))),S=new Set(all), hub=all.filter(i=>V[i].filter(j=>S.has(j)).length===5);
if(hub.length!==1)return false;const h=hub[0];S.delete(h);const left=new Set(S);for(let i=0;i<5;i++){const s=left.values().next().value;if(s===undefined)return false;const cc=[s];left.delete(s);for(const v of cc){const nb=V[v].filter(u=>S.has(u));if(nb.length!==2)return false;for(const u of nb)if(left.delete(u))cc.push(u);}if(cc.length!==5||cc.filter(v=>V[h].includes(v)).length!==1)return false;}return left.size===0;}
function solve(z){let orbits=0,all=0,counts=[0,0,0,0,0,0],hit=null,hist=Array(36).fill(0);
function process(del){all++;if(seen[del])return;const weight=mark(del);orbits++;const P=M^del;
const H=new Uint32Array(25),T=new Uint32Array(625),U=Array.from({length:25},()=>[]);for(let i=0;i<25;i++)H[i]=M^((1<<(i+1))-1);
for(const [q,list,ids] of cuts){if(!list.some(p=>!(p&del)))continue;const [i,j,k]=ids;if(ids.length<2)throw Error("small shore cycle");if(ids.length===2)H[i]&=~(1<<j);else if(ids.length===3)T[25*i+j]|=1<<k;else U[ids.at(-1)].push(q);}
function dfs(W,Q,k){if(k===z+1){counts[0]+=weight;if(bad(P,Q,9))return;counts[1]+=weight;if(bad(P,Q,12))return;counts[2]+=weight;if(bad(P,Q,15))return;counts[3]+=weight;if(bad(P,Q,27))return;counts[4]+=weight;if(!starPent(P,Q))throw Error('non-cactus '+P+','+Q);let a=0,b=0; for(let j=0;j<5;j++){if((P>>>(5*j)&31)===31)a++;if((Q>>>(5*j)&31)===31)b++;} hist[6*a+b]+=weight;if(!hit||(a===0&&b===0))hit=[P,Q,a,b];return;}
while(W){if(k+pop(W)<z+1)break;const b=W&-W,i=idx(b),newQ=Q|b;W^=b;
if(k>=3&&U[i].some(u=>(u&newQ)===u))continue;let rest=W&H[i];for(let a=Q;a;a&=a-1)rest&=~T[25*idx(a&-a)+i];dfs(rest,newQ,k+1);}}
dfs(M,0,0);}
function gen(s,k,m){if(!k){process(m);return}for(let i=s;i<=25-k;i++)gen(i+1,k-1,m|(1<<i));}gen(0,z,0);return {z,all,orbits,counts,hit,hist};}
for(let z=0;z<=12;z++){const a=solve(z);console.log(JSON.stringify(a));}

```
