# Fault-tolerant shared baseline calibration in the 303/304-wrap square

The [303/304-wrap LCM bank](https://github.com/eliottcassidy2000/math/blob/7b777b12d3fcc8fa184392af5d7b91fe6fd281ce/research/collatz-petersen-lcm-square-303-304-and-baseline-rank.md) needs exactly **7 adaptive or 10 fixed calibration reads** on either rail to determine its whole baseline vector when one calibration cell may be wrong. This restricts calibration queries to repeats of the edge-baseline types belonging to the new bank; it does not optimize over all cells in the square or jointly optimize calibration and primary edge queries. The adaptive cost matches the [larger threshold-calibration square](https://github.com/eliottcassidy2000/math/blob/6e7db483ebd78de1f44f917cdfd4891f6730ff77/research/collatz-petersen-shared-threshold-calibration.md) even with this different query alphabet.

## Copies without larger asymptotic aperture

For each edge lcm L use the usual primary cell (U,LV). Its intact baseline repeats on each calibration cell
```
(U−k, L(V+k)),  k=1,2,...,10.
```
The product exceeds LUV by L[k(U−V)−k²]. Along the same root progressions this offset is eventually positive and larger than the fixed strip widths, but divided by UV it tends to zero. It therefore clears the two intended upper-order thresholds without moving through another wrap at any of the ten scales. The limiting normalized squared radius stays Y/min a_i because k is bounded. Distinct k give distinct products eventually, and different leading slopes cannot collide. The replay verifies every primary/calibration product is distinct, both orders give the advertised baseline on every calibration copy, and the full square obeys the previously proved cap.

## Exact query budgets

A scale is a ten-column hypothesis and one baseline type is a binary row, allowing a known row complement. For both banks the ten full baseline words are distinct, so recovering the full vector distinguishes all ten scales, even though the reconstruction need not output a scale. For adaptive depth q, each hypothesis has q+1 distinct padded transcripts with at most one lie (the lie can occur at any one of the q steps, or nowhere). Distinct hypotheses have disjoint sets for a correct decoder. Since 10(6+1)>2^6, six is impossible. The exact recurrence gives seven. It tracks the feasible scales after zero and one discrepancies, and permits unrestricted repetitions at the type level. In the seven-step witnesses there are enough checked physical copies on every branch.

For a fixed bank, each pair of distinct baseline words must differ at three selected queries. The replay grants up to three copies of each type; granting more cannot improve the minimum, as three copies already fulfill every constraint that includes that type. The search branches on a deficient opposing word pair and tries each of its query types. Pairwise-disjoint deficient sets give a lower bound on added reads. Both banks have optimum ten; the check reports the attaining multiset for each one. This is a stock-of-physical-products condition, not a claim that ten independent abstract dimensions are required.

The 7 calibration reads followed by the 15 primary reads give a **22-cell adaptive pipeline**. With one fault across the entire pipeline, the baseline is correct and at most one of the 15 calibrated replies is wrong, so the usual Petersen reader for no mark versus one marked scale can finish. The corresponding fixed pipeline uses 25 cells. These are pipeline upper bounds, not lower bounds on a direct class decoder. A fault in a noiseless linear-basis calibration, by contrast, can contaminate many derived edge values; correcting the baseline first is the essential difference.

```js
const E=[];for(let i=0;i<5;i++)E.push([i,(i+1)%5],[i,i+5],[i+5,5+(i+2)%5]);
const N=Array.from({length:10},(_,i)=>E.flatMap(([a,b])=>a===i?[b]:b===i?[a]:[]));
const gcd=(a,b)=>b?gcd(b,a%b):a, lcm=(a,b)=>a/gcd(a,b)*b;
function rank(B){const b=[];for(let x of B){for(let i=9;i>=0&&x;i--)if(x>>i&1){if(b[i])x^=b[i];else{b[i]=x;break;}}}return b.filter(Boolean).length;}
function solve(start,W){
 const C=Array.from({length:12},(_,i)=>start+i), P=C.map((u,i)=>C.map((v,j)=>{const L=lcm(u,v),forb=C.reduce((s,a,k)=>k!==i&&k!==j&&L%a===0?s|1<<k:s,0);return [L,forb];}));
 let best=null, count=0;
 for(let e=0;e<12;e++)for(let f=e+1;f<12;f++){
 const mm=4095^(1<<e)^(1<<f), bag=C.flatMap((_,i)=>mm>>i&1?[i]:[]), m=C[bag[0]];
 const Adj=C.map((a,i)=>C.reduce((s,b,j)=>i!==j&&(mm>>j&1)&&!(P[i][j][1]&mm)&&P[i][j][0]<(W+1)*m?s|1<<j:s,0));
 if(bag.some(i=>N[0].length>Adj[i].toString(2).replaceAll("0","").length))continue;
 const V=Array(10).fill(-1);V[0]=bag[0];const order=[1,4,5,2,3,6,7,8,9];
 function rec(d,free){
  if(d===9){
   count++;const A=V.map(i=>C[i]),Q=E.map(([i,j])=>P[V[i]][V[j]][0]),Y=Math.max(...Q),R=rank(Q.map(q=>A.reduce((s,a,i)=>s|((Math.floor(q/a)&1)<<i),0)));
   if(!best||R<best.R||R===best.R&&Y/m<best.Y/best.m)best={A,Q,Y,m,R};
   return;
  }
  const i=order[d];let opts=free;
  for(const j of N[i])if(V[j]>=0)opts&=Adj[V[j]];
  for(let b=opts;b;b&=b-1){const x=31-Math.clz32(b&-b);if(d>0&&d<3&&x<V[order[d-1]])continue;V[i]=x;rec(d+1,free^(1<<x));V[i]=-1;}
 }
 rec(0,mm^(1<<bag[0]));
 }
 return {count,best};
}

const bit=i=>1<<i, U=1023;
function budget(Q){
 Q=[...new Set(Q.map(x=>Math.min(x,U^x)))].filter(Boolean);
 const P=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++){
 const s=Q.flatMap((q,k)=>((q>>i)^(q>>j))&1?[k]:[]);if(s.length)P.push([i,j,s]);}
 function ad(d){
  const mem=new Map();
  function go(a,b,n){
   const z=a|b;if(!P.some(([i,j])=>(z>>i&1)&&(z>>j&1)))return true;
   if(!n)return false;const k=[a,b,n].join();if(mem.has(k))return mem.get(k);
   for(const [i,j] of P)if((z>>i&1)&&(z>>j&1)&&n<(a>>i&1)+(a>>j&1)+1)return false;
   for(const v of Q){
    const w=U^v;if(!(v&z)||!(w&z))continue;
    if(go(a&v,(b&v)|(a&w),n-1)&&go(a&w,(b&w)|(a&v),n-1)){mem.set(k,true);return true;}
   }
   mem.set(k,false);return false;
  }
  return go(U,0,d);
 }
 let n=1;while(!ad(n))n++;
 let opt=Infinity,best, c=Array(Q.length).fill(0),seen=new Set();
 const cs=P.map(x=>x[2]).filter((q,i,ls)=>!ls.some((r,j)=>i!==j&&(r.length<q.length||r.length===q.length&&j<i)&&r.every(k=>q.includes(k)))).sort((a,b)=>a.length-b.length);
 function fix(d){
  if(d>=opt)return;const key=c.join("");if(seen.has(key))return;seen.add(key);
  const todo=cs.map(a=>[a,3-a.reduce((s,k)=>s+c[k],0)]).filter(x=>x[1]>0);
  if(!todo.length){opt=d;best=c.slice();return;}
  const used=new Set();let lb=0;
  for(const [a,h] of todo)if(!a.some(i=>used.has(i))){lb+=h;a.forEach(i=>used.add(i));}
  if(d+lb>=opt)return;
  for(const i of todo[0][0])if(c[i]<3){c[i]++;fix(d+1);c[i]--;}
 }
 fix(0);return [n,opt,best?.flatMap((c,i)=>c?[[Q[i],c]]:[])];
}
for(const [s,w,r,h] of [[297,303,297,1],[298,304,1227,1535]]){const {best:{A,Q}}=solve(s,w);
 const v=Q.map(q=>A.reduce((s,a,i)=>s|((Math.floor(q/a)&1)<<i),0));
 const ans=budget(v);if(ans[0]!==7||ans[1]!==10)throw Error("budget");
 const T=100000n,Y=BigInt(Math.max(...Q)),D=1536n*T;
 const a=D*Y+1n,b=D+BigInt(h),M=a*b,R=Y*(b+10n);
 const orders=A.map(z=>BigInt(z)*M-BigInt(((z*h-r)%1536+1536)%1536));
 if(R*R>=BigInt(w+1)*orders.reduce((x,y)=>x<y?x:y))throw Error("square");
 const products=new Set();
 for(let i=0;i<Q.length;i++)for(let k=0n;k<=10n;k++){
   const q=BigInt(Q[i]),P=q*(a-k)*(b+k);
   if(products.has(P))throw Error("reuse"); products.add(P);
   if(k)for(let j=0;j<10;j++)for(const d of [0n,12n])if(Number(P/(orders[j]+d)&1n)!==(v[i]>>j&1))throw Error("raw");
 }
 console.log(r, v, ans);
}

```
