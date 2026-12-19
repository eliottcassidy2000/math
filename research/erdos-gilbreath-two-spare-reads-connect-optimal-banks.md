# Two spare reads connect all 59 optimal Gilbreath banks

**FINITE-EXACT.** This resolves the reconfiguration question in [Littlewood's four-island census](littlewood-gilbreath-optimal-pin-bank-reconfiguration-cubes.md). Use precisely the cap-ten 46-gap model, the wheel through 7, no supplied span, and the 43 prescribed third-row entries. A bank is legal when it forces exactly the two reference tapes. Each move adds or drops exactly one read. The sharp cap for connecting all 59 optimum banks is **17** slots, two above optimum.

The lower bound is the earlier census: 15 is minimal, so at cap 16 every segment between distinct size-15 banks is a single replacement (one add and one drop). Those replacements have four separate components.

The new upper bound uses a **nonoptimal 16-read bridge in each of three links**. Let A be in the 11-bank component and B in one of the three four-cubes. For each line below, I is a verified 16-read bank, and each of A and B differs from I by one element outside I. Thus `A → A∪I → I → I∪B → B` stays at size at most 17, using single additions/deletions (split each arrow into its single-read operations). All supersets of legal banks stay legal. The only new legality checks are the three I's. This is the same principle as reopening an inner routing layer in the [positive Petersen slice](euler-pollock-positive-inner-paths-reconnect-petersen.md), except the routing layer here is above the optimum in read count.

| Cube | Island bank A | Bridge I | Cube bank B | DFS states at I |
|---|---|---|---|---:|
| 1 | 1,3,9,10,12,14,15,18,23,27,30,31,34,38,42 | 1,3,9,10,12,14,15,18,22,24,27,30,31,34,38,42 | 1,3,9,10,12,15,18,22,24,27,30,31,36,38,42 | 14093 |
| 2 | 1,3,9,10,12,14,15,18,23,27,30,31,36,38,42 | 1,3,9,10,12,14,15,18,23,25,28,30,31,36,38,42 | 1,3,9,10,12,14,15,18,23,25,28,36,37,38,42 | 11341 |
| 3 | 1,3,9,10,12,14,15,18,23,27,30,31,34,38,42 | 1,3,9,10,12,14,15,18,22,23,26,30,31,34,38,42 | 1,3,9,10,12,15,18,22,23,26,30,31,36,38,42 | 9689 |

## Exact replay (JavaScript)

```js
const O=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292];
const links=[[[1,3,9,10,12,14,15,18,23,27,30,31,34,38,42],[1,3,9,10,12,14,15,18,22,24,27,30,31,34,38,42],[1,3,9,10,12,15,18,22,24,27,30,31,36,38,42],14093],[[1,3,9,10,12,14,15,18,23,27,30,31,36,38,42],[1,3,9,10,12,14,15,18,23,25,28,30,31,36,38,42],[1,3,9,10,12,14,15,18,23,25,28,36,37,38,42],11341],[[1,3,9,10,12,14,15,18,23,27,30,31,34,38,42],[1,3,9,10,12,14,15,18,22,23,26,30,31,34,38,42],[1,3,9,10,12,15,18,22,23,26,30,31,36,38,42],9689]];
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const W=D(D(D(D(O).map(x=>x/2)))), ab=Math.abs;
const val=(a,b,c,d)=>ab(ab(ab(d-c)-ab(c-b))-ab(ab(c-b)-ab(b-a)));
function read(A){
  const pin=new Set(A), g=[], pos=[0], found=[]; let nodes=0;
  function f(s,a,b,c){
    nodes++;
    const j=g.length;
    if(j===46){found.push(pos.slice());return;}
    for(let x=1;x<=5;x++){
      if(j>=3&&pin.has(j-3)&&val(g[j-3],g[j-2],g[j-1],x)!==W[j-3])continue;
      const h=s+2*x, u=a|1<<(h%3), v=b|1<<(h%5), w=c|1<<(h%7);
      if(u===7||v===31||w===127)continue;
      g.push(x);pos.push(h);f(h,u,v,w);pos.pop();g.pop();
    }
  }
  f(0,1,1,1);
  const targets=new Set([O.join(),O.map(x=>x===78?82:x).join()]);
  if(found.length!==2||!found.every(x=>targets.has(x.join())))throw Error("bad bank");
  return nodes;
}
for(const [A,I,B,n] of links){
  if(A.length!==15||I.length!==16||B.length!==15||
     new Set([...A,...I]).size!==17||new Set([...B,...I]).size!==17)
    throw Error("bad link");
  read(A);read(B);if(read(I)!==n)throw Error("bridge count");
}
```

The seeds A in the table belong to the same 11-bank component; the seeds B lie one per cube, as in Littlewood's census. Inside any original component each exchange is realizable at cap 16, so the three verified bridges connect the whole set. This establishes paths among legal finite read banks, not actual prime adjacency.

## Stronger result: every optimal pair has a shortest route at cap 17

[Littlewood independently closed the two-spare question](https://github.com/eliottcassidy2000/math/blob/4d8e7c625e631e66548dd3eed061425203b84c34/research/littlewood-gilbreath-optimal-pin-bank-reconfiguration-cubes.md#sharp-buffer-17-slots-suffice) with the same bridge for the hard cube. The cap does more than connect the four components: **every pair of optimal banks A,B has a legal route of exactly |A△B| single-read operations.** No outside read is needed. The diameter among the 59 optima at cap 17 is therefore **18** operations (eight pairs attain it).

For each pair, the search only adds a required read in B or deletes a read not in B. Every such route is shortest in the ambient add/delete graph, since each operation changes one membership bit. A search state is a subset of A∪B and never deletes A∩B. Memoization is valid for that ordered pair: feasibility of the suffix depends only on the current set and on B. The numbers of pairs for replacement distance 1 through 9 are `111,193,239,277,309,299,203,72,8`. All 1,711 pairs passed. Use the previously verified 59 endpoints and [38 necessary supports](littlewood-gilbreath-exact-fifteen-pin-frontier-inverse.md) as pruning, not as a sufficient truth test for intermediate banks. The program independently counts tapes for each intermediate bank not already known valid or ruled out by a necessary support.

Append this to the JavaScript replay above. The two input arrays below reproduce the public endpoint and necessary-support data.

```js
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
function good(x){
  if(cache.has(x))return cache.get(x);
  let result=false;
  if(E.every(e=>e&x)){
    try { read(marks.flatMap((b,i)=>x&b?[i]:[])); result=true; }
    catch(e) { if(e.message!=="bad bank")throw e; }
  }
  cache.set(x,result);
  return result;
}
function monotone(a,b){
  const visited=new Set();
  function f(x,n){
    if(x===b)return true;
    if(visited.has(x))return false;
    visited.add(x);
    if(n>15)for(let z=x&~b;z;z&=z-1n){
      const y=x^(z&-z);
      if(good(y)&&f(y,n-1))return true;
    }
    if(n<17)for(let z=b&~x;z;z&=z-1n){
      if(f(x|(z&-z),n+1))return true;
    }
    return false;
  }
  return f(a,15);
}
const h=new Uint16Array(10);
for(let i=0;i<F.length;i++)for(let j=i+1;j<F.length;j++){
  h[pop(F[i]&~F[j])]++;
  if(!monotone(F[i],F[j]))throw Error("missing monotone path "+[i,j]);
}
if(String([...h])!=="0,111,193,239,277,309,299,203,72,8")throw Error("distance census");
```
