# The Hoffman–Singleton hidden-color Ferrers observer costs exactly 24

The worst-case observation cost is **24**, in contrast to six imposed pins. The [fixed 24-query bank](https://github.com/eliottcassidy2000/math/blob/c58c7f061d055da9da95571e5032cc11d4d46188/research/hoffman-singleton-ferrers-hidden-color-observer-seventeen-to-twenty-four.md) leaves all 25 vertices of one shore and one vertex on the other. The five attachments of the latter are bridges, so only legal pentagons remain. On the all-unchanged transcript an observing strategy deletes exactly its queried sites, so a better strategy would leave a safe induced subgraph of at least 27 sites. Conversely any such subgraph supplies a fixed bank by querying its complement. Thus it suffices to exclude 27 sites, since being free of induced cycles divisible by three is hereditary.

The [first shore census](https://github.com/eliottcassidy2000/math/blob/90eba789c9647f18d5b273127726568cc44ff7d8/research/ramanujan_hoffman_singleton_nine_per_shore_necessary.md) excludes every 27-site split with a shore of eight or fewer using cycles of lengths 6, 9 and 12. Up to shore interchange the remaining five cases are below. In **every case** the same three forbidden lengths suffice. Numbers are labeled vertex sets, not counts modulo symmetry.

| Kept P+Q | P-deletion orbits | No 6 | No 6 or 9 | No 6, 9 or 12 |
|---|---:|---:|---:|---:|
| 18+9 | 545 | 143,500 | 95,000 | 0 |
| 17+10 | 1,182 | 109,500 | 57,000 | 0 |
| 16+11 | 2,177 | 11,500 | 0 | 0 |
| 15+12 | 3,448 | 180,750 | 113,750 | 0 |
| 14+13 | 4,662 | 566,250 | 393,750 | 0 |

The minimal obstruction restriction at height 27 is strictly stronger than filtering by just 6 and 9. In particular, 393,750 of the most balanced 14+13 splits pass both but fail at 12. This does not claim that these three lengths suffice at all survivor sizes. The original [optimal imposed-pin census](https://github.com/eliottcassidy2000/math/blob/c236717fb9cbd59d3382ff1e3ed7e98c07987233/research/moore-seven-ferrers-optimal-repair-census.md) and the [weighted minimax atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/b385d82fbc25cd1611882584ccdb0fd57760d195/abstract-concepts/observed-guard-repair-weighted-transversal-moore-seven.md) explain the two meanings of the budget.

## Exact method

In the standard F₅ chart, P(a,b) joins Q(c,d) when d=b+ac. Generate P-deletion orbits via the following five actions on P: (a+1,b), (a,b+1), (a,b−a), (2a,b), (a,−b). The respective simultaneous Q actions are (c,d+c), (c,d+1), (c+1,d), (3c,d), (−c,−d). Each preserves the equation and the intrashore moves. Thus it is enough to test one P deletion set per orbit and multiply by the orbit size, without identifying any Q candidates within a representative. The replay reports the sum of orbit sizes, which equals binom(25,r) for each r=7,…,11.

Enumerate the 5,250 physical hexagons, all induced because any chord would create a triangle or square. Q pairs forbidden by live two-Q hexagons give a compatibility graph. Enumerate cliques in increasing label order and reject any subset completing a live hexagon with a larger Q support. For the last two splits, prune these on the step that inserts their largest Q label; this is exact because all previously inserted labels are smaller. There cannot be a hexagon supported on only one Q site (that site has just one neighbor in any P pentagon), or on no Q sites. Test lengths 9 and 12 by walking induced paths from their minimum vertex. Each next vertex must have no edge to the past path apart from its immediate predecessor, except that adjacency to the start alone closes an induced cycle. All cycles in scope are found by trying both choices for the first edge.

## Standalone JavaScript replay

```js
const REPORT=console.log;

const n=50,V=Array.from({length:n},()=>[]),add=(a,b)=>{if(!V[a].includes(b)){V[a].push(b);V[b].push(a)}};
for(let a=0;a<5;a++)for(let b=0;b<5;b++){add(5*a+b,5*a+(b+1)%5);add(25+5*a+b,25+5*a+(b+2)%5);for(let c=0;c<5;c++)add(5*a+b,25+5*c+(b+a*c)%5);}
const by=Array.from({length:25},()=>Array.from({length:25},()=>[])),C=new Map();
for(let a=0;a<n;a++){let x=[a];function dfs(){
 let s=x.at(-1);if(x.length===6){if(V[s].includes(a)&&x[1]<s){let p=0,q=0;for(let j of x)if(j<25)p|=1<<j;else q|=1<<(j-25);if(!C.has(q))C.set(q,new Set());C.get(q).add(p);let b=q&(q-1);if(b&&!(b&(b-1)))by[31-Math.clz32(q&-q)][31-Math.clz32(q)].push(p);}return;}
 for(let j of V[s])if(j>a&&!x.includes(j)){x.push(j);dfs();x.pop();}
}dfs();}
const byQ=new Map([...C].map(([q,p])=>[q,[...p]]));
if([...byQ.values()].reduce((s,v)=>s+v.length,0)!==5250)throw Error("hexagon bank");
const adj=V.map(vs=>[vs.filter(e=>e<25).reduce((s,j)=>s|(1<<j),0),vs.filter(e=>e>=25).reduce((s,j)=>s|(1<<(j-25)),0)]);
const pop=x=>{let a=0;for(;x;x&=x-1)a++;return a};
function test(P,Q,cap){
 function alive(u){return u<25?(P>>u)&1:(Q>>(u-25))&1}
 for(let s=0;s<50;s++)if(alive(s)){
  const low=s<25?1<<s:0,high=s>=25?1<<(s-25):0;
  function walk(v,dep,A,B){
   if(dep>=cap)return false;
   const vl=v<25?1<<v:0,vh=v>=25?1<<(v-25):0;
   for(const u of V[v])if(u>s&&alive(u)){
    const l=u<25?1<<u:0,h=u>=25?1<<(u-25):0;if((l&A)||(h&B))continue;
    const na=adj[u][0]&A&~vl,nb=adj[u][1]&B&~vh;
    if(na===low&&nb===high&&dep>=5&&((dep+1)%3===0))return true;
    else if(!na&&!nb&&walk(u,dep+1,A|l,B|h))return true;
   }return false;
  }
  if(walk(s,1,low,high))return true;
 }
 return false;
}


for(const run of [()=>{const g=[
(a,b)=>[(a+1)%5,b],(a,b)=>[a,(b+1)%5],(a,b)=>[a,(b-a+5)%5],(a,b)=>[(2*a)%5,b],(a,b)=>[a,(5-b)%5]
].map(fn=>Array.from({length:5},(_,a)=>Array.from({length:32},(_,m)=>{let v=0;for(let b=0;b<5;b++)if(m&(1<<b)){const [i,j]=fn(a,b);v|=1<<(5*i+j)}return v;})));
const seen=new Uint8Array(1<<25), M=(1<<25)-1;
const all=[];
for(let r=7;r<=9;r++){
const counts=[0,0,0,0,0], repcounts=[0,0,0,0,0];let reps=0, tot=0, maxSurv=null;
function process(del){
 if(seen[del])return;
 seen[del]=1;const orbit=[del];
 for(let k=0;k<orbit.length;k++){const u=orbit[k];for(const g0 of g){const w=g0[0][u&31]|g0[1][(u>>>5)&31]|g0[2][(u>>>10)&31]|g0[3][(u>>>15)&31]|g0[4][u>>>20];if(!seen[w]){seen[w]=1;orbit.push(w);}}}
 const size=orbit.length;reps++;tot+=size;const want=r+2,P=M^del;
 let B=new Uint32Array(25);for(let i=0;i<25;i++)for(let j=i+1;j<25;j++)if(by[i][j].every(p=>p&del))B[i]|=1<<j;
 function add(k){counts[k]+=size;repcounts[k]++;}
 function rec(k,W,Q){if(k===want){
    add(0);
    for(let z=Q;z;z=(z-1)&Q){if(pop(z)<=2)continue;let L=byQ.get(z);if(L&&L.some(p=>!(p&del)))return;}
    add(1);
    if(test(P,Q,9))return;add(2);
    if(test(P,Q,12))return;add(3);
    if(test(P,Q,27))return;add(4);maxSurv=[P,Q];return;
   }
   while(W){if(k+pop(W)<want)return;let b=W&-W,i=31-Math.clz32(b);W^=b;rec(k+1,W&B[i],Q|b);}
 }
 rec(0,M,0);
}
function gen(a,k,mask){if(!k){process(mask);return}for(let j=a;j<=25-k;j++)gen(j+1,k-1,mask|(1<<j));}
gen(0,r,0);const obj={r,counts,repcounts,reps,tot,maxSurv};all.push(obj);REPORT(obj);
}
return all;},()=>{const g=[
(a,b)=>[(a+1)%5,b],(a,b)=>[a,(b+1)%5],(a,b)=>[a,(b-a+5)%5],(a,b)=>[(2*a)%5,b],(a,b)=>[a,(5-b)%5]
].map(fn=>Array.from({length:5},(_,a)=>Array.from({length:32},(_,m)=>{let v=0;for(let b=0;b<5;b++)if(m&(1<<b)){const [i,j]=fn(a,b);v|=1<<(5*i+j)}return v;})));
const seen=new Uint8Array(1<<25), M=(1<<25)-1;
const all=[];
for(let r=10;r<=11;r++){
const counts=[0,0,0,0,0], repcounts=[0,0,0,0,0];let reps=0, tot=0, maxSurv=null;
function process(del){
 if(seen[del])return;
 seen[del]=1;const orbit=[del];
 for(let k=0;k<orbit.length;k++){const u=orbit[k];for(const g0 of g){const w=g0[0][u&31]|g0[1][(u>>>5)&31]|g0[2][(u>>>10)&31]|g0[3][(u>>>15)&31]|g0[4][u>>>20];if(!seen[w]){seen[w]=1;orbit.push(w);}}}
 const size=orbit.length;reps++;tot+=size;const want=r+2,P=M^del;
 let B=new Uint32Array(25);for(let i=0;i<25;i++)for(let j=i+1;j<25;j++)if(by[i][j].every(p=>p&del))B[i]|=1<<j;
 const bad=Array.from({length:25},()=>[]);for(const [q,L] of byQ)if(pop(q)>2&&L.some(p=>!(p&del)))bad[31-Math.clz32(q)].push(q); function add(k){counts[k]+=size;repcounts[k]++;}
 function rec(k,W,Q){if(k===want){
    add(1);
    if(test(P,Q,9))return;add(2);
    if(test(P,Q,12))return;add(3);
    if(test(P,Q,27))return;add(4);maxSurv=[P,Q];return;
   }
   while(W){if(k+pop(W)<want)return;let b=W&-W,i=31-Math.clz32(b);W^=b;const N=Q|b;let okay=true;for(const h of bad[i])if((h&N)===h){okay=false;break;}if(okay)rec(k+1,W&B[i],N);}
 }
 rec(0,M,0);
}
function gen(a,k,mask){if(!k){process(mask);return}for(let j=a;j<=25-k;j++)gen(j+1,k-1,mask|(1<<j));}
gen(0,r,0);const obj={r,counts,repcounts,reps,tot,maxSurv};all.push(obj);REPORT(obj);
}
return all;}])run();
```
