# The shortest Gilbreath bank route need not minimize full-buffer visits

The [59-bank reconfiguration census](https://github.com/eliottcassidy2000/math/blob/28fc8992af9fa0bed672f0371efb45f8924c453e/research/erdos-gilbreath-two-spare-reads-connect-optimal-banks.md) makes a 17-slot cap sufficient for every shortest route, and the [island analysis](https://github.com/eliottcassidy2000/math/blob/d21e499b0d6ce3c808387eaf16216ee119685731/research/heraclitus-gilbreath-two-spare-slots-connect-optimal-banks.md#the-cost-in-visits-to-capacity-even-on-nonshortest-routes) minimizes the number of visits to size 17 over paths of any length. Those two objectives are incompatible for **92 of the 1,711** endpoint pairs. Shortest routes need up to four visits, even though unrestricted routes never need more than three. At four pairs an unrestricted route takes only two visits while every shortest route takes at least four.

| Minimum full-buffer visits, length unrestricted | Minimum visits on a shortest route | Pairs |
|---:|---:|---:|
| 0 | 0 | 415 |
| 1 | 1 | 604 |
| 1 | 2 | 4 |
| 2 | 2 | 152 |
| 2 | 3 | 20 |
| 2 | 4 | 4 |
| 3 | 3 | 448 |
| 3 | 4 | 64 |

For a small exact tradeoff, take

    A = 1,3,9,10,12,14,15,18,23,27,30,31,34,41,42
    B = 1,3,9,10,12,15,18,22,23,26,30,31,36,41,42

They differ in three replacements. The six-move shortest route needs two visits to 17; the shortest route with only one visit takes **ten** moves. To get the ten-move value, contract each exchange through size 16 to unit cost. A path with a single visit to 17 consists of such exchanges plus one transition between optimum banks with replacement distance two, charged two exchange units. Indeed the size-16 bank on each side of the sole visit has a size-15 predecessor or successor, so both are contained in the same size-17 union. Taking the minimum over those one-visit transitions gives five exchange units, or ten single-read moves.

## Why the shortest-path count is exact

Each route between banks A and B has at least |A XOR B| moves. The cited census attains this with cap 17, so any shortest route must only add from B and only delete from outside B. On this acyclic interval state space, search with an allowance of r visits to size 17, starting r at the unrestricted island lower bound. Increment the count precisely on an addition from 16 to 17. Additions preserve legality; for deletions use the full 59-bank list at size 15 and the exact prefix oracle at size 16. Cache the largest exhausted allowance per state. The oracle rejects a bank iff it has a third tape on the 7-wheel. The short list of exact mismatch supports below is just a prefilter, not a sufficient legality test.

This is a finite inverse-observation routing theorem. It makes no claim that the two target tapes occur as consecutive primes.

## Replay

The first part uses the bank list and prefilter supports of the cited finite censuses; the shortest-route visit search and weighted contraction finish the comparison.

```js
function replay(){
const O=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292];
const links=[[[1,3,9,10,12,14,15,18,23,27,30,31,34,38,42],[1,3,9,10,12,14,15,18,22,24,27,30,31,34,38,42],[1,3,9,10,12,15,18,22,24,27,30,31,36,38,42],14093],[[1,3,9,10,12,14,15,18,23,27,30,31,36,38,42],[1,3,9,10,12,14,15,18,23,25,28,30,31,36,38,42],[1,3,9,10,12,14,15,18,23,25,28,36,37,38,42],11341],[[1,3,9,10,12,14,15,18,23,27,30,31,34,38,42],[1,3,9,10,12,14,15,18,22,23,26,30,31,34,38,42],[1,3,9,10,12,15,18,22,23,26,30,31,36,38,42],9689]];
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const W=D(D(D(D(O).map(x=>x/2)))), ab=Math.abs;
const val=(a,b,c,d)=>ab(ab(ab(d-c)-ab(c-b))-ab(ab(c-b)-ab(b-a)));
const endpoints=[[1,3,9,10,12,14,15,18,23,27,30,31,34,38,42],[1,3,9,10,12,14,15,18,23,27,30,31,34,41,42],[1,3,9,10,12,14,15,18,23,27,30,31,36,38,42],[2,3,9,10,12,14,15,18,23,27,30,31,34,38,42],[2,3,9,10,12,14,15,18,23,27,30,31,34,41,42],[1,3,9,10,12,14,18,19,23,27,30,31,36,38,42],[2,3,9,10,12,14,15,18,23,27,30,31,36,38,42],[2,3,9,10,12,14,15,18,23,27,30,31,36,41,42],[2,3,9,10,12,14,18,19,23,27,30,31,36,38,42],[2,3,7,10,12,14,15,18,23,27,30,31,36,38,42],[2,3,7,10,12,14,18,19,23,27,30,31,36,38,42],[1,3,7,10,12,15,18,22,24,27,30,31,36,38,42],[1,3,9,10,12,15,18,22,24,27,30,31,36,38,42],[1,3,7,10,12,15,18,22,24,28,30,31,36,38,42],[1,3,7,10,12,18,19,22,24,27,30,31,36,38,42],[2,3,7,10,12,15,18,22,24,27,30,31,36,38,42],[1,3,9,10,12,15,18,22,24,28,30,31,36,38,42],[1,3,9,10,12,18,19,22,24,27,30,31,36,38,42],[2,3,9,10,12,15,18,22,24,27,30,31,36,38,42],[1,3,7,10,12,18,19,22,24,28,30,31,36,38,42],[2,3,7,10,12,15,18,22,24,28,30,31,36,38,42],[2,3,7,10,12,18,19,22,24,27,30,31,36,38,42],[1,3,9,10,12,18,19,22,24,28,30,31,36,38,42],[2,3,9,10,12,15,18,22,24,28,30,31,36,38,42],[2,3,9,10,12,18,19,22,24,27,30,31,36,38,42],[2,3,7,10,12,18,19,22,24,28,30,31,36,38,42],[2,3,9,10,12,18,19,22,24,28,30,31,36,38,42],[1,3,7,10,12,14,15,18,23,25,28,36,37,38,42],[1,3,9,10,12,14,15,18,23,25,28,36,37,38,42],[1,3,7,10,12,14,15,18,23,25,28,36,37,39,42],[1,3,7,10,12,14,18,19,23,25,28,36,37,38,42],[2,3,7,10,12,14,15,18,23,25,28,36,37,38,42],[1,3,9,10,12,14,15,18,23,25,28,36,37,39,42],[1,3,9,10,12,14,18,19,23,25,28,36,37,38,42],[2,3,9,10,12,14,15,18,23,25,28,36,37,38,42],[1,3,7,10,12,14,18,19,23,25,28,36,37,39,42],[2,3,7,10,12,14,15,18,23,25,28,36,37,39,42],[2,3,7,10,12,14,18,19,23,25,28,36,37,38,42],[1,3,9,10,12,14,18,19,23,25,28,36,37,39,42],[2,3,9,10,12,14,15,18,23,25,28,36,37,39,42],[2,3,9,10,12,14,18,19,23,25,28,36,37,38,42],[2,3,7,10,12,14,18,19,23,25,28,36,37,39,42],[2,3,9,10,12,14,18,19,23,25,28,36,37,39,42],[1,3,7,10,12,15,18,22,23,26,30,31,36,38,42],[1,3,9,10,12,15,18,22,23,26,30,31,36,38,42],[1,3,7,10,12,15,18,22,23,26,30,31,36,41,42],[1,3,7,10,12,18,19,22,23,26,30,31,36,38,42],[2,3,7,10,12,15,18,22,23,26,30,31,36,38,42],[1,3,9,10,12,15,18,22,23,26,30,31,36,41,42],[1,3,9,10,12,18,19,22,23,26,30,31,36,38,42],[2,3,9,10,12,15,18,22,23,26,30,31,36,38,42],[1,3,7,10,12,18,19,22,23,26,30,31,36,41,42],[2,3,7,10,12,15,18,22,23,26,30,31,36,41,42],[2,3,7,10,12,18,19,22,23,26,30,31,36,38,42],[1,3,9,10,12,18,19,22,23,26,30,31,36,41,42],[2,3,9,10,12,15,18,22,23,26,30,31,36,41,42],[2,3,9,10,12,18,19,22,23,26,30,31,36,38,42],[2,3,7,10,12,18,19,22,23,26,30,31,36,41,42],[2,3,9,10,12,18,19,22,23,26,30,31,36,41,42]];
const supports=[[42],[10],[3],[1,2],[8,12],[12,16],[16,18],[15,19],[14,18],[27,28,30],[31,37,41],[31,37,39],[34,36,37],[38,39,41],[1,4,7,9],[0,4,7,9],[0,7,8,9],[23,24,25,26],[25,26,29,30],[31,32,35,36],[1,6,16,23,24],[0,2,16,23,24],[18,21,22,33,34,40],[14,21,22,33,34,40],[4,6,9,11,16,23,24],[18,21,22,33,35,36,37],[21,22,23,25,26,38,39],[21,22,23,33,35,40,41],[25,26,27,28,33,34,40],[14,21,22,33,35,36,37],[24,26,27,28,29,33,35,36,37,39,41],[24,26,27,28,29,33,35,36,37,38,40],[2,4,6,11,13,14,16,23,25,35,36,37],[0,1,6,8,11,13,14,16,23,25,35,36,37],[2,4,6,11,13,14,16,17,20,21,22,23,25],[0,1,6,8,11,13,14,16,17,20,21,22,23,25],[2,4,6,11,13,14,16,22,24,25,26,27,28,29],[0,1,6,8,11,13,14,16,22,24,25,26,27,28,29]];
const marks=Array.from({length:43},(_,i)=>1n<<BigInt(i)),
      mask=a=>a.reduce((r,i)=>r|marks[i],0n);
const F=endpoints.map(mask), E=supports.map(mask), cache=new Map();
const pop=a=>{let n=0;for(;a;a&=a-1n)n++;return n;};
for(const f of F){
  cache.set(f,true);
  for(const b of marks)if(!(f&b))cache.set(f|b,true);
}
const diff=D, G=O.slice(1).map((x,i)=>(x-O[i])/2), bit=i=>1n<<BigInt(i);
const T=new Uint8Array(6**4);
for(let a=1;a<=5;a++)for(let b=1;b<=5;b++)for(let c=1;c<=5;c++)for(let d=1;d<=5;d++)
 T[216*a+36*b+6*c+d]=diff(diff(diff([a,b,c,d])))[0];
const order=G.map(a=>[a,...[1,2,3,4,5].filter(b=>b!==a)]);
function rival(m){
 const pin=W.map((_,i)=>(m&bit(i))!==0n), g=[];
 let mismatch=0n;
 function go(s,m3,m5,m7,changed){
  const L=g.length;
  if(L===46){
   if(!changed)return false;
   for(let i=0;i<W.length;i++)if(T[216*g[i]+36*g[i+1]+6*g[i+2]+g[i+3]]!==W[i])
    mismatch|=bit(i);
   return mismatch!==0n;
  }
  const h=L<3?0:216*g[L-3]+36*g[L-2]+6*g[L-1];
  for(const a of order[L]){
   if(L>=3&&pin[L-3]&&T[h+a]!==W[L-3])continue;
   const y=s+2*a,u=m3|(1<<(y%3)),v=m5|(1<<(y%5)),w=m7|(1<<(y%7));
   if(u===7||v===31||w===127)continue;
   g.push(a);if(go(y,u,v,w,changed||a!==G[L]))return true;g.pop();
  }
  return false;
 }
 go(0,1,1,1,false);return mismatch;
}


function good(x){
  if(cache.has(x))return cache.get(x);
  let result=false;
  if(E.every(e=>e&x)){
    result=!rival(x);
  }
  cache.set(x,result);
  return result;
}
const comp=new Int8Array(F.length).fill(-1),groups=[];
for(let i=0;i<F.length;i++)if(comp[i]<0){const L=[i],j=groups.length;comp[i]=j;for(let a of L)for(let b=0;b<F.length;b++)if(comp[b]<0&&pop(F[a]^F[b])===2){comp[b]=j;L.push(b);}groups.push(L);}
let hard=-1, center=groups.findIndex(g=>g.length===11);
function dist(G,H){return Math.min(...G.flatMap(i=>H.map(j=>pop(F[i]&~F[j]))));}
for(let i=0;i<groups.length;i++)if(dist(groups[i],groups[center])===3)hard=i;
const by={}, witness={},counts={};let max=0,scans=0,diffs=0;
for(let i=0;i<F.length;i++)for(let j=i+1;j<F.length;j++){
 const a=F[i],b=F[j],d=pop(a&~b),x=comp[i],y=comp[j];
 const lower=x===y?0:x!==hard&&y!==hard?1:x===center||y===center?2:3;
 let route=[],best=lower;const V=new Map();
 function solve(s,n,r){
  if(s===b)return true;
  if(V.has(s)&&V.get(s)>=r)return false;
  V.set(s,r);scans++;
  if(n>15)for(let z=s&~b;z;z&=z-1n){const k=z&-z,g=s^k;if(n===16?!cache.has(g):!good(g))continue;route.push([-1,marks.indexOf(k)]);if(solve(g,n-1,r))return true;route.pop();}
  if(n<17&&r>=Number(n===16))for(let z=b&~s;z;z&=z-1n){const k=z&-z;route.push([1,marks.indexOf(k)]);if(solve(s|k,n+1,r-Number(n===16)))return true;route.pop();}
  return false;
 }
 while(!solve(a,15,best)){best++;if(best>d)throw Error([i,j,d,lower]);}
 const k=lower+","+best;
 (by[d]??={})[k]=((by[d]??={})[k]??0)+1;
 counts[k]=(counts[k]??0)+1;
 if(best>lower&&!witness[k])witness[k]={d,i,j,A:endpoints[i],B:endpoints[j],route};
 if(best>lower)diffs++;
 max=Math.max(max,best);
}
if(diffs!==92||max!==4||JSON.stringify(Object.entries(counts).sort())!==JSON.stringify(Object.entries({"0,0":415,"1,1":604,"1,2":4,"2,2":152,"2,3":20,"2,4":4,"3,3":448,"3,4":64}).sort()))throw Error("visit census");
const Z=F.map((v,i)=>F.map((w,j)=>i===j?0:pop(v^w)===2?1:Infinity));
for(let k=0;k<F.length;k++)for(let i=0;i<F.length;i++)for(let j=0;j<F.length;j++)Z[i][j]=Math.min(Z[i][j],Z[i][k]+Z[k][j]);
let q=Infinity;for(let i=0;i<F.length;i++)for(let j=0;j<F.length;j++)if(pop(F[i]^F[j])===4)q=Math.min(q,Z[1][i]+2+Z[j][48]);
if(q!==5||pop(F[1]^F[48])!==6)throw Error("detour");
return {counts,witness};
}
console.log(replay());
```
