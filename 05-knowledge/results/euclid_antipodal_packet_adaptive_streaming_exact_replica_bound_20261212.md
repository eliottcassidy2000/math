# Adaptive packet switches do not beat 26 streaming digits at half-length 16

The binary antipodal clock at dyadic half-length 16 has 2,048 rotation classes. Read any odd-exponent packet of the Gauss–Euler normalized quartic family by acquiring prefixes of its uniformizer-digit stream; cost is the total length acquired over all packets. Changing packet or returning to a previously opened packet is allowed adaptively. The exact worst-case cost is **26 digits**. This differs from the [11 freely indexed bits](https://github.com/eliottcassidy2000/math/blob/25c5844826b18b763c44c7fd172000602b6f1d98/05-knowledge/results/riemann_antipodal_packet_sparse_digits_adaptive_gap_20261212.md), since here skipping earlier digits does not avoid prefix cost. It complements [Euler's nonadaptive two-packet frontier](https://github.com/eliottcassidy2000/math/blob/e7562de217711d4cc013013e7af85171f4ea6d30/05-knowledge/results/euler_antipodal_packet_parallel_precision_pareto_20261212.md) and [Gauss's common precision reconstruction](https://github.com/eliottcassidy2000/math/blob/d67cb42496b4bf7961fb5fca46c2893e0ff852cb/05-knowledge/results/gauss_antipodal_bad_packet_families_and_combined_precision_20261212.md).

The lower bound scales to **25d/16+1 total streaming digits** at every dyadic half-length d≥16, even with arbitrary adaptive packet switches. On the embedded family of repeated length-16 half-words, this bound is exact. There is no all-input upper bound at larger lengths claimed here.

## Finite decision problem

Generate the digit values of all sixteen odd packet exponents on one representative of each rotation class, modulo pi^32, using the cyclotomic reduction and division from Gauss's replay. Two channels can be merged if every prefix length induces the same partition; the sixteen reduce to eight distinct partition towers.

A state is a candidate list and the acquired prefix lengths. For any channel find the first bit that differs within the list. There is no need ever to pay for a shorter extension of that same channel: it yields a deterministic answer in this state and can be deferred until more bits of that channel are needed. The exact minimax branches on the two replies to that first distinguishing bit, with the increase in acquired precision as its cost. Stop at a singleton. Additionally if there is a pair agreeing on every fully affordable individual channel, that state cannot be solved, regardless of how reads are interleaved.

At budget 25 the search concludes negatively (26 calls with the affordable-channel prune). Either exponent 3 or 5 alone separates every class at depth 26. In fact the stronger problem with the **first digit of each packet free** still cannot be solved at charged budget 24: the replay visits 8,354 calls and 4,186 memo states for this stronger exclusion. It suffices to memoize by the acquired lengths and one surviving representative, since together those determine the entire list.

## Replica lower bound

Repeat each half-word cell b=d/16 times. Normalization by (1−zeta)/2 cancels the geometric sum of the repeated cells, so the small normalized coefficient is embedded by zeta_small=zeta_big^b. The packet maps commute with that embedding, with exponent reduced mod32 in the small chart. Uniformizer valuations are multiplied by b, because v_(pi_big)(1−zeta_big^b)=b and multiplication by units does not change valuation. Replication preserves distinct rotation classes (any rotation matching a nonconstant replica must send its sign-change grid to itself).

A large prefix of length n gives exactly the equality partition of the corresponding small prefix of length ceil(n/b) on this embedded family. If its length is positive and that small depth is r, its cost is at least b(r−1)+1. A winning big strategy of total cost at most 25b would therefore furnish a winning small strategy with Σ(r−1)≤24, since at least one packet was acquired on each successful path. This contradicts the first-digit-free exclusion. On replicas, one packet at the big precision 25b+1 singles out the small 26-digit classes by the same valuation test.

## Replay

```js
function bank(d){
 const mod=(x,q)=>(x%q+q)%q,zero=()=>new Uint8Array(d),one=zero();one[0]=1;
 const mul=(u,v)=>{const w=zero();for(let i=0;i<d;i++)if(u[i])for(let j=0;j<d;j++)w[(i+j)%d]=(w[(i+j)%d]+(i+j<d?1:-1)*u[i]*v[j])&3;return w;};
 const pow=(u,n)=>{let w=one;for(;n;n>>=1,u=mul(u,u))if(n&1)w=mul(w,u);return w;};
 const tau=(u,a)=>{const v=zero();for(let i=0;i<d;i++){const j=mod(-a*i,2*d);v[j%d]=(j<d?1:-1)*u[i]&3;}return v;};
 const A=u=>Uint8Array.from({length:d},(_,i)=>i?(((u>>(i-1))&1)-((u>>i)&1))&3:(1-(u&1)-((u>>(d-1))&1))&3);
 const seen=new Set(),R=[],M=(1<<d)-1,rot=u=>((u<<1)&M)|((u>>(d-1)^1)&1);
 for(let u=0;u<=M;u++)if(!seen.has(u)){R.push(u);let q=u;do{seen.add(q);q=rot(q);}while(u!==q);}
 function digits(z){const a=Array.from(z);let s=0;for(let j=0;j<2*d;j++){const b=a.reduce((q,x)=>q+x,0)&1;s|=b<<j;
    a[0]-=b;let x=a[0]-a.reduce((q,x)=>q+x,0)/2;a[0]=x&3;for(let i=1;i<a.length;i++){x+=a[i];a[i]=x&3;}}
    return s;
 }
 const E=Array.from({length:d},(_,i)=>2*i+1);
 const B=E.map(a=>R.map(r=>{const u=A(r);return digits(mul(pow(u,a),tau(u,a)));}));
 return {R,E,B};
}
const raw=(function adaptive(R,E,B,budget){
 const N=R.length,ct=x=>x?31-Math.clz32(x&-x):32, mask=d=>d===32?-1:(1<<d)-1;
 const rows=[];
 for(let j=0;j<E.length;j++){
  let key="";
  for(let d=0;d<=32;d++){
   const M=new Map();for(const x of B[j]){const v=x&mask(d);if(!M.has(v))M.set(v,M.size);key+=String.fromCharCode(M.get(v));}
  }
  if(!rows.some(z=>z.key===key))rows.push({key,j});
 }
 const C=rows.map(({j})=>B[j]),E0=rows.map(({j})=>E[j]), K=C.length;let calls=0,dead=0;
 const memo=new Map(),known=Array(K).fill(0);
 let maxBad=0;
 function go(A,left){
  if(++calls>5e6)throw Error("budget");if(A.length<=1)return true;
  if(A.length>2**left)return false;
  const key=A[0]+":"+known.join(",");
  if(memo.has(key))return memo.get(key);
  let moves=[];
  for(let i=0;i<K;i++){
    let v=0;for(const a of A)v|=C[i][a]^C[i][A[0]];
    let d=ct(v)+1,cost=d-known[i];
    if(d===33||cost>left)continue;
    if(cost<=0)throw Error("disagreement already read");
    moves.push({i,d,cost,b:1<<(d-1)});
  }
  if(!moves.length){memo.set(key,false);return false;}
  // If any pair agrees at every fully affordable channel, no sequence can separate it.
  const Q=A.map(a=>moves.map(({i})=>C[i][a]&mask(Math.min(32,known[i]+left))).join(","));
  if(new Set(Q).size!==A.length){dead++;memo.set(key,false);return false;}
  moves.sort((u,v)=>u.cost-v.cost);
  for(const {i,d,cost,b} of moves){
    const out=[[],[]];for(const a of A)out[(C[i][a]&b)?1:0].push(a);
    const old=known[i];known[i]=d;const win=out.sort((u,v)=>v.length-u.length).every(p=>go(p,left-cost));known[i]=old;
    if(win){memo.set(key,true);return true;}
  }
  memo.set(key,false);return false;
 }
 const all=R.map((_,i)=>i), successes=[];
 // No transcript information before the first useful paid prefix.
 for(let i=0;i<K;i++){
   let v=0;for(const x of C[i])v|=x^C[i][0];const d=ct(v)+1;
   if(d>budget||d>32)continue;
   known[i]=d;
   const A=[[],[]];for(const j of all)A[(C[i][j]&(1<<(d-1)))?1:0].push(j);
   const r=A.map(S=>go(S,budget-d));known[i]=0;
   successes.push([E0[i],d,...r]);
 }
 return {budget,K,E0,calls,memo:memo.size,dead,successes};
});
const free=(function adaptive(R,E,B,budget){
 const N=R.length,ct=x=>x?31-Math.clz32(x&-x):32, mask=d=>d===32?-1:(1<<d)-1;
 const rows=[];
 for(let j=0;j<E.length;j++){
  let key="";
  for(let d=0;d<=32;d++){
   const M=new Map();for(const x of B[j]){const v=x&mask(d);if(!M.has(v))M.set(v,M.size);key+=String.fromCharCode(M.get(v));}
  }
  if(!rows.some(z=>z.key===key))rows.push({key,j});
 }
 const C=rows.map(({j})=>B[j]),E0=rows.map(({j})=>E[j]), K=C.length;let calls=0,dead=0;
 const memo=new Map(),known=Array(K).fill(0);
 let maxBad=0;
 function go(A,left){
  if(++calls>5e6)throw Error("budget");if(A.length<=1)return true;
  if(A.length>2**left)return false;
  const key=A[0]+":"+known.join(",");
  if(memo.has(key))return memo.get(key);
  let moves=[];
  for(let i=0;i<K;i++){
    let v=0;for(const a of A)v|=C[i][a]^C[i][A[0]];
    let d=ct(v)+1,cost=known[i]?d-known[i]:d-1;
    if(d===33||cost>left)continue;
    if(cost<=0)throw Error("disagreement already read");
    moves.push({i,d,cost,b:1<<(d-1)});
  }
  if(!moves.length){memo.set(key,false);return false;}
  // If any pair agrees at every fully affordable channel, no sequence can separate it.
  const Q=A.map(a=>moves.map(({i})=>C[i][a]&mask(Math.min(32,known[i]+left+(known[i]?0:1)))).join(","));
  if(new Set(Q).size!==A.length){dead++;memo.set(key,false);return false;}
  moves.sort((u,v)=>u.cost-v.cost);
  for(const {i,d,cost,b} of moves){
    const out=[[],[]];for(const a of A)out[(C[i][a]&b)?1:0].push(a);
    const old=known[i];known[i]=d;const win=out.sort((u,v)=>v.length-u.length).every(p=>go(p,left-cost));known[i]=old;
    if(win){memo.set(key,true);return true;}
  }
  memo.set(key,false);return false;
 }
 const all=R.map((_,i)=>i), successes=[];
 // No transcript information before the first useful paid prefix.
 for(let i=0;i<K;i++){
   let v=0;for(const x of C[i])v|=x^C[i][0];const d=ct(v)+1;
   if(d-1>budget||d>32)continue;
   known[i]=d;
   const A=[[],[]];for(const j of all)A[(C[i][j]&(1<<(d-1)))?1:0].push(j);
   const r=A.map(S=>go(S,budget-(d-1)));known[i]=0;
   successes.push([E0[i],d,...r]);
 }
 return {budget,K,E0,calls,memo:memo.size,dead,successes};
});
const {R,E,B}=bank(16);
const fail=raw(R,E,B,25), stronger=free(R,E,B,24);
if(R.length!==2048||fail.calls!==26||stronger.calls!==8354||stronger.memo!==4186||fail.successes.some(t=>t[2]&&t[3])||stronger.successes.some(t=>t[2]&&t[3]))throw Error('lower');
for(const a of [3,5])if(new Set(B[E.indexOf(a)].map(x=>x&((1<<26)-1))).size!==2048)throw Error('upper');
console.log({fail,stronger});
```
