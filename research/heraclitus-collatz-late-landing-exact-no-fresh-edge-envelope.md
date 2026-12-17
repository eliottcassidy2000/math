# A named late Collatz landing loses at least 31.25% of the forward envelope before any reverse search

The [sharp forward survival estimate](https://github.com/eliottcassidy2000/math/blob/b1aa47d46dc85e1442b5eebfc6cd258f6e4958fe/research/collatz-marked-first-drop-sharp-exponential-and-power-rate.md) has order N^(−3/2) exp(−NI) on the marked parity registers. For a **single named landing** after at least 96 free bits, more than **31.25%** of that surviving envelope has no fresh incoming edge at all. This gives a multiplicative bound without fixing a reverse length, and without treating different landings as independent. It does not bound the union of joins at all later times, and an available edge need not reach a smaller seed.

## Orientation filter

After an odd shortcut on the plus rail, the height is 2 mod 3. Each subsequent even halving toggles the nonzero class. After r≥1 terminal halvings, the existing parent was even, and the alternate odd parent exists exactly when the height is 2 mod 3, i.e. when r is even. After a final odd step the alternate even parent always exists. Thus the exact obstruction is an **odd positive terminal run of halving steps**, counted from the most recent odd step. The same criterion holds on the minus rail: the class after an odd step and the condition for an odd predecessor are both reflected. The marked cylinders have already seen an odd step when the free-register window starts.

## Exact worst suffix fraction

Take the final m free parity bits. Condition on every actual earlier word and its positive multiplicative height margin. The real condition on the suffix after a fixed seed-index limit is a walk with increments B−log₃2, exactly as in the cited forward envelope. Write R for the height ratio at the start of the suffix. A suffix prefix with j steps and k odds survives precisely when R·3^k>2^j. The exact fractions are constant between finitely many rational breakpoints 2^j/3^k. Enumerate their right-hand plateaus; at a breakpoint the strict condition is the preceding plateau. No logarithmic rounding or bound on seed height is used.

The DP records the current odd count and the parity of the trailing even run. An odd step resets the second register, an even step toggles it. Only the all-even suffix can depend on that register before the window; at the last plateau it can always be treated as eligible for a lower bound on the forbidden proportion, and this bound is attained for a choice of initial parity. Taking the minimum forbidden fraction over all starting margins gives:

| Free suffix length | Exact minimum proportion of surviving suffixes with no fresh edge |
|---:|---:|
| 3 | 1/4 |
| 8 | 5/19 |
| 16 | 650/2247 |
| 24 | 92865/311354 |
| 32 | 15239402/50340566 |
| 48 | 497316278208/1617735005826 |
| 64 | 15177329739023088/48970997211410016 |
| 80 | 501506629006603301164/1610154858271456449105 |
| 96 | 17524195831243789141202382/56072479506662753528699689 |

The 96-bit value is strictly greater than 5/16. It applies uniformly after conditioning and hence also after averaging over earlier words with their true weights. At a fixed time the finite carry exceptions have zero limiting density, as in the original proof. Conversely, appending a final odd move to any surviving prefix gives a survivor with a fresh even predecessor, so this screen cannot change the N^(−3/2) exponential order of the **edge-eligible** envelope. It changes the constant without assessing whether the reverse path can pay the height cost.

## Exact replay (JavaScript)

```js
function lower(m){
const a=Array.from({length:m+1},(_,j)=>2n**BigInt(j)),b=Array.from({length:m+1},(_,j)=>3n**BigInt(j));
const rank=Array.from({length:m+1},()=>new Uint16Array(m+1)),cuts=[[0,0]];
for(let j=1;j<=m;j++)for(let k=0;k<=j;k++)if(a[j]>b[k])cuts.push([j,k]);
cuts.sort(([j,k],[u,v])=>a[j]*b[v]<a[u]*b[k]?-1:a[j]*b[v]>a[u]*b[k]?1:0);
cuts.forEach(([j,k],i)=>rank[j][k]=i);
let M=0n,N=1n,info=null;
for(let c=0;c<cuts.length;c++){
 let C=Array(2*(m+1)).fill(0n);C[0]=1n;
 for(let j=1;j<=m;j++){
  const Y=Array(C.length).fill(0n);
  for(let k=0;k<=j;k++)if(rank[j][k]<=c){
   if(k<j){Y[2*k]+=C[2*k+1];Y[2*k+1]+=C[2*k];}
   if(k>0)Y[2*k]+=C[2*k-2]+C[2*k-1];
  }
  C=Y;
 }
 let all=0n,bad=0n;for(let i=0;i<C.length;i++){all+=C[i];if(i&1)bad+=C[i]}
 if(c===cuts.length-1&&(m&1)) bad--; // all-zero extension: choose the prior parity giving a fresh edge
 if(info===null||bad*N<M*all){M=bad;N=all;info=cuts[c]}
}
return [m,String(M),String(N),info];
}
const out=[3,8,16,24,32,48,64,80,96].map(lower);
if(JSON.stringify(out)!==JSON.stringify([[3,"1","4",[1,0]],[8,"5","19",[0,0]],[16,"650","2247",[8,5]],[24,"92865","311354",[16,10]],[32,"15239402","50340566",[5,3]],[48,"497316278208","1617735005826",[2,1]],[64,"15177329739023088","48970997211410016",[18,11]],[80,"501506629006603301164","1610154858271456449105",[15,9]],[96,"17524195831243789141202382","56072479506662753528699689",[31,19]]]))throw Error("suffix census");
if(16n*BigInt(out.at(-1)[1])<=5n*BigInt(out.at(-1)[2]))throw Error("31.25 percent");
```
