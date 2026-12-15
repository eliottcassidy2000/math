# All 6,300 optimal Hoffman–Singleton observer banks form one orbit

Two independent exact searches established [24 as the worst-case observation cost](https://github.com/eliottcassidy2000/math/blob/70f635af1a69c298b63dafaa00754fa5495deca8/research/hoffman-singleton-ferrers-observer-exact-twenty-four.md), with [an independent replay](https://github.com/eliottcassidy2000/math/blob/62251a5dee350f563cc9ea2818bce1aaa83332f1/research/ramanujan_hoffman_singleton_exact_twenty_four_observed_reads.md). This note classifies the **fixed** banks attaining it, equivalently the safe 26-site remainders. There are exactly **6,300 labeled banks in one full automorphism orbit**. Every remainder is five separate pentagons joined by bridges to a common apex, one bridge per pentagon. Although the simplest construction leaves 25 sites on one named shore, the same shape can be strongly mixed relative to that chart. This is an abstract guard problem, not the actual sextic.

## Shore census at 26 sites

Fix the physical pentagon–pentagram chart with shores P and Q. Each row of the table designates the larger shore as P; the equal shore split is counted only once. The middle columns count sites after successively forbidding induced lengths 6, 9 and 12, and the last column tests all remaining induced lengths divisible by three through 24.

| Kept P+Q | No 6 | No 6,9 | No 6,9,12 | Safe |
|---|---:|---:|---:|---:|
| 25+1 | 25 | 25 | 25 | 25 |
| 24+2 | 0 | 0 | 0 | 0 |
| 23+3 | 0 | 0 | 0 | 0 |
| 22+4 | 0 | 0 | 0 | 0 |
| 21+5 | 1,500 | 0 | 0 | 0 |
| 20+6 | 29,250 | 11,000 | 0 | 0 |
| 19+7 | 206,250 | 121,750 | 0 | 0 |
| 18+8 | 721,250 | 429,500 | 0 | 0 |
| 17+9 | 1,137,500 | 572,750 | 0 | 0 |
| 16+10 | 785,250 | 248,500 | 1,250 | 1,250 |
| 15+11 | 1,028,625 | 355,625 | 1,875 | 1,875 |
| 14+12 | 3,216,500 | 1,724,250 | 0 | 0 |
| 13+13 | 4,750,250 | 2,762,250 | 0 | 0 |

The symmetry P(a,b)↦Q(a,2b), Q(c,d)↦P(−2c,2d) interchanges the shores; substitution in d=b+ac and in the within-row ±1/±2 edges checks it. Thus there are 50 banks of unordered split 25+1, 2500 of split 16+10 and 3750 of split 15+11, with none in the other splits. I checked the structure separately on the 42 retained representatives from the half-census: removing the unique vertex of degree five yields five components, each a pentagon with exactly one former attachment. For a mixed 16+10 example under the conventional labeling, take apex 24 and keep
```
2, 3, 4, 6, 8, 9, 11, 12, 14, 15, 17, 19, 20, 22, 23, 24, 25, 26, 30, 31, 37, 39, 40, 41, 45, 46
```

The replay adapts the cited census of 27 sites but allows 26 and explicitly runs the longer-cycle and shape checks. The five listed affine generators preserve the graph: on (a,b) they act by (a+1,b), (a,b+1), (a,b−a), (2a,b), and (a,−b); their simultaneous Q actions are (c,d+c), (c,d+1), (c+1,d), (3c,d), and (−c,−d). For every orbit of deleted P sets, all Q sets of the desired size are checked at one representative. Multiplication by the P orbit size gives labeled counts. Q-pair compatibility and larger hexagon supports just prune impossible partial banks. In the chordless path search the initial vertex is the smallest; the next vertex can only close to the start or have no other contact with the established path, so neither longer induced cycles nor witnesses visiting both shores are excluded in advance.

## Full automorphism orbit and the apex count

The [order of the full graph automorphism group is 252,000](https://link.springer.com/content/pdf/10.1023/A%3A1025136524481.pdf#page=6), as established by Hafner. For a whole-shore-plus-one bank, any stabilizer fixes the unique apex and preserves the remaining shore. The shore-preserving subgroup has order 1,000: an automorphism preserving the shores must send each P pentagon to a P pentagon, and the Q neighborhoods are the other affine lines of F5². Thus its action on P is a collineation preserving the vertical direction. Over F5 it is affine: after composing with an affine map to fix an affine basis, preserving horizontal, vertical and diagonal parallel classes leaves just a common additive coordinate map fixing 1, hence the identity. In coordinates the original action is
```
(a,b) ↦ (alpha*a+beta, gamma*a+delta*b+epsilon).
```
Here alpha is nonzero, delta is ±1 to preserve the P pentagon edges, and beta,gamma,epsilon are arbitrary. Each of these 1000 maps induces the required Q action, preserving the Q pentagrams. Their action on Q is transitive. So a bank stabilizer has order 1000/25=40, giving a full orbit of 252000/40=6300. It follows that every safe bank in the census is in that orbit. By vertex transitivity there are 126 optimum banks for every named apex. The [local action on its seven neighbors](https://www.math.auckland.ac.nz/~hafner/his.pdf#page=16) is the full S7 (Hafner, Lemma 28). Every bank at that apex omits exactly two of these neighbors, so all 21 named omitted pairs receive the same number of banks. Thus there are **exactly six** optimum banks per apex and omitted neighboring pair.

## The six banks are the six cyclic subgroups on the five retained neighbors

Put the apex at Q(0,0) for the whole-P construction. The five kept neighbors are P(a,0), and the two omitted neighbors are Q(0,2),Q(0,−2). Stabilizing the apex in the P-preserving affine subgroup forces gamma=epsilon=0. On the kept labels its action is a↦alpha a+beta; independently delta=±1 swaps the two omitted labels. Thus the bank stabilizer inside the apex stabilizer S7 is exactly AGL(1,5) times S2 on the omitted pair. AGL(1,5) is the normalizer in S5 of its cyclic translation group of order five. Consequently for a fixed apex and a fixed omitted pair, the six optimum banks are naturally labeled by the six order-five cyclic subgroups of the permutations of the remaining five neighbors. The label of a transported bank is the conjugate of the original translation group, so it is independent of which transporting automorphism is chosen. This is a marked cyclic structure on the five bridge attachments; it is not the order of their placement in an arbitrarily drawn shore chart.

## Replay

```js
const OUT=console.log;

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



function doBanks(start,end){
const g=[(a,b)=>[(a+1)%5,b],(a,b)=>[a,(b+1)%5],(a,b)=>[a,(b-a+5)%5],(a,b)=>[(2*a)%5,b],(a,b)=>[a,(5-b)%5]]
.map(fn=>Array.from({length:5},(_,a)=>Array.from({length:32},(_,m)=>{let v=0;for(let b=0;b<5;b++)if(m&(1<<b)){const [i,j]=fn(a,b);v|=1<<(5*i+j)}return v;})));
const seen=new Uint8Array(1<<25), ALL=(1<<25)-1, banks=[];
for(let r=start;r<=end;r++){
 const cnt=[0,0,0,0], records=[];let reps=0,tot=0;
 function process(del){
  if(seen[del])return;
  seen[del]=1;const orb=[del];
  for(let k=0;k<orb.length;k++){const u=orb[k];for(const h of g){const w=h[0][u&31]|h[1][(u>>>5)&31]|h[2][(u>>>10)&31]|h[3][(u>>>15)&31]|h[4][u>>>20];if(!seen[w]){seen[w]=1;orb.push(w)}}}
  const sz=orb.length;reps++;tot+=sz;
  const want=r+1,P=ALL^del,compat=new Uint32Array(25);
  for(let i=0;i<25;i++)for(let j=i+1;j<25;j++)if(by[i][j].every(p=>p&del))compat[i]|=1<<j;
  const bad=Array.from({length:25},()=>[]);
  for(const [q,L] of byQ)if(pop(q)>2&&L.some(p=>!(p&del)))bad[31-Math.clz32(q)].push(q);
  function rec(k,W,Q){
   if(k===want){cnt[0]+=sz;if(test(P,Q,9))return;cnt[1]+=sz;if(test(P,Q,12))return;cnt[2]+=sz;if(test(P,Q,26))return;cnt[3]+=sz;records.push([P,Q,sz]);return;}
   while(W){if(k+pop(W)<want)return;const bit=W&-W,j=31-Math.clz32(bit),N=Q|bit;W^=bit;
    let ok=true;for(const v of bad[j])if((v&N)===v){ok=false;break}
    if(ok)rec(k+1,W&compat[j],N);
   }
  }
  rec(0,ALL,0);
 }
 function gen(a,k,mask){if(!k){process(mask);return;}for(let j=a;j<=25-k;j++)gen(j+1,k-1,mask+(1<<j))}
 gen(0,r,0);
 banks.push({r,cnt,reps,tot,records});OUT({r,cnt,reps,tot,nrecs:records.length,example:records[0]??null});
}
return banks;
}
const bank=doBanks(0,12),expected=[25,0,0,0,0,0,0,0,0,1250,1875,0,0];
let reps=0,half=0;
for(const row of bank){
 if(row.cnt[3]!==expected[row.r])throw Error("bank count");
 for(const [P,Q,mult] of row.records){
  const S=new Set(Array.from({length:50},(_,i)=>i).filter(i=>i<25?P>>i&1:Q>>(i-25)&1));
  const g=V.map(a=>a.filter(z=>S.has(z)));
  const apices=[...S].filter(i=>g[i].length===5);
  if(apices.length!==1)throw Error("apex");
  const v=apices[0], unseen=new Set(S);unseen.delete(v);let components=0;
  while(unseen.size){
   const a=unseen.values().next().value,w=[a];unseen.delete(a);
   for(let i=0;i<w.length;i++)for(const z of g[w[i]])if(unseen.has(z)){unseen.delete(z);w.push(z);}
   if(w.length!==5||w.some(i=>g[i].filter(z=>z!==v).length!==2)||
      w.filter(i=>g[i].includes(v)).length!==1)throw Error("pentagon shape");
   components++;
  }
  if(components!==5)throw Error("component count");
  reps++;half+=mult;
 }
}
if(reps!==42||half!==3150)throw Error("incorrect totals");
console.log({reps,total:2*half});
```
