# The first eight-million Proth–Gilbreath shock: exact local repair at 5897

After the [seven-test online four-million certificate](https://github.com/eliottcassidy2000/math/blob/6b28dfaa7950431208804d00b186f9de588e3690/research/shannon-gilbreath-seven-test-online-four-million-sharp161-ambiguous-endpoint.md), the actual tape's [six jumps](https://github.com/eliottcassidy2000/math/blob/9bef9ff49c312fbaa488237aedb1c9789fa2ebf4/research/euclid-gilbreath-eight-million-actual-sharp-row174.md) take the common depth to 174. The [adjacent-swap witness](https://github.com/eliottcassidy2000/math/blob/b9b31d19d99b9cf8e80703e70d5262caf96e4ca5/research/hadamard-gilbreath-eight-million-row174-seven-wheel-obstruction.md) forces 5897 or 15887 for any wheel certificate at row 174. I tested **the whole online right-edge collar**, rather than just that witness:

* At the 55 stopping prefixes from 5,418,116 through 5,418,170 inclusive, both additions **5897** and **15887** are individually sufficient to recover the true **maximum compatible right-edge height** at every depth 160–200. The maximum is attained by the actual tape. Equivalently throughout this collar every cell whose true right-edge value is binary is forced to that binary value, since the bands already fix parity.
* With the seven tests alone, a row-174 right-edge entry at prefix 5,418,153 reaches 5. At prefix **5,418,163** a compatible tape is still nonbinary at **row 190**. Thus any common online deadline for this prefix is at least 191, although the actual tape already has a binary row 174. With either addition every right edge in this collar is binary at row 174 and all later checked depths.
* Revealing just one actual half-gap, raw site **5,417,987 = 5**, also recovers the same collar maxima, keeping only the original seven tests. No endpoint is supplied in any replay.

These are sharp local rejections from coarse data, **not yet** the whole-prefix row-174 certificate at 8,388,608 gaps. A right-edge computation leaves earlier interior cells outside the verified window uncontrolled.

## Why the replay is online

Start at initial prime 3 and advance all candidate positions permitted by the next supplied band and each test. Do not use future bands to decide which endpoints survive at a stopping prefix. In the enlarged collar a shared singleton at layer 5,417,915 is found using forward reachability; it sits before the left edge of every tested difference cone. For each prefix independently, start the backward pass from **all** forward-reachable endpoints for that prefix. A singleton cut in this pruned graph splits the paths into independent block choices. The last block keeps all its allowable endpoints. A multiway decision diagram computes each absolute-difference entry pointwise on those same named choices; the maximum is the largest of its terminal heights.

For example at layer 5,418,139 the inherited seven tests already force the terminal position 93,688,213, but the depth-163 right-edge maximum is 6 while the observed value is 2. The extra ambiguity is inside the history, not in the endpoint. The endpoint-stable edit at raw sites 5,417,987 and 5,417,988 changes (5,3) to (3,5), and its only nontrue candidate position is 93,685,639 = 5897×15887. The same edit survives at the earlier and later tested collars before either factor is added; e.g. at depth 179 and prefix 5,418,153 it gives height 2. This proves the local lower bound on any additional prime and explains why merely learning the tie at a terminal layer cannot repair it.

## Exact replay

```js
function near(Q=[3,5,7,11,13,61,151],left=5418116,N=5418170,D=200){
 const lim=94000000, sieve=new Uint8Array((lim>>1)+1),P=new Int32Array(N+1);let k=0;
 for(let i=3;i<lim&&k<=N;i+=2)if(!sieve[i>>1]){P[k++]=i;for(let j=i*i;j<lim;j+=2*i)sieve[j>>1]=1;}if(k!==N+1)throw Error("sieve");
 const baseAt=new Map(),local=new Map(),lo=new Uint8Array(N),hi=new Uint8Array(N),record=left-D-300;
 let base=3,S=[0],lastSingleton=-1;
 for(let i=0;i<N;i++){
  const x=(P[i+1]-P[i])/2,l=x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1),h=l<3?l:l+2;
  lo[i]=l;hi[i]=h;base+=2*l;const sn=new Set();
  for(const p of S)for(const q of h===l?[p]:[p,p+1]){const n=base+4*q;if(Q.every(v=>n===v||n%v))sn.add(q)}
  S=[...sn];if(i+1>=record){baseAt.set(i+1,base);local.set(i+1,S);}
  if(i+1<=left-D-1&&i+1>=record&&S.length===1)lastSingleton=i+1;
 }
 if(lastSingleton<0)throw Error("no singleton");
 const out=[];
 for(let J=left;J<=N;J++){
  const live=new Map([[J,new Set(local.get(J))]]);
  for(let i=J-1;i>=lastSingleton;i--){
   const next=live.get(i+1),s=new Set();for(const k of local.get(i))if(next.has(k)||(hi[i]>lo[i]&&next.has(k+1)))s.add(k);
   live.set(i,s);
  }
  const blocks=[],owner=new Map();let last=lastSingleton;
  for(let i=last+1;i<=J;i++)if(live.get(i).size===1||i===J){
   const xs=[],w=[];function rec(j,k){if(j===i){xs.push(w.slice());return;}const n=live.get(j+1);
    if(n.has(k)){w.push(lo[j]);rec(j+1,k);w.pop();}
    if(hi[j]>lo[j]&&n.has(k+1)){w.push(hi[j]);rec(j+1,k+1);w.pop();}}
   rec(last,[...live.get(last)][0]);let m=blocks.length;blocks.push({last,xs,entry:baseAt.get(last)+4*[...live.get(last)][0]});for(let v=last;v<i;v++)owner.set(v,m);last=i;
  }
  let nodes=[],mem=new Map(),cache=new Map();
  function node(v,c){if(c.every(x=>x===c[0]))return c[0];let k=[v,...c].join(),z=mem.get(k);if(z!==undefined)return z;z=256+nodes.length;nodes.push([v,c,Math.max(...c.map(x=>x<256?x:nodes[x-256][2]))]);mem.set(k,z);return z;}
  function diff(a,b){if(a===b)return 0;if(a<256&&b<256)return Math.abs(a-b);if(a>b)[a,b]=[b,a];let k=a+":"+b,z=cache.get(k);if(z!==undefined)return z;
   const X=nodes[a-256],Y=nodes[b-256],v=Math.min(X?.[0]??Infinity,Y?.[0]??Infinity);
   z=node(v,blocks[v].xs.map((_,j)=>diff(X?.[0]===v?X[1][j]:a,Y?.[0]===v?Y[1][j]:b)));cache.set(k,z);return z;}
  const begin=J-D-1;
  const row=Array.from({length:D+1},(_,j)=>{const v=owner.get(begin+j),x=blocks[v];return node(v,x.xs.map(w=>w[begin+j-x.last]));});
  const tr=Array.from({length:D+1},(_,j)=>(P[begin+j+1]-P[begin+j])/2);
  const tests={5418135:162,5418137:169,5418145:173,5418153:179,5418161:185}, wit=[];
  function witness(g){const edits=[],displaced=[],F=new Set;function factor(n){const s=[];for(let d=2;d*d<=n;d+=d===2?1:2)if(n%d===0){s.push(d);do n/=d;while(n%d===0);}if(n>1)s.push(n);return s;}
    while(g>=256){const [v,C,M]=nodes[g-256],i=C.findIndex(x=>(x<256?x:nodes[x-256][2])===M), b=blocks[v];g=C[i];let p=b.entry;for(const [j,x] of b.xs[i].entries()){const u=b.last+j,a=(P[u+1]-P[u])/2;p+=2*x;if(a!==x)edits.push([u,a,x]);if(p!==P[u+1]){displaced.push([u+1,p]);const w=factor(p);if(w.length>1||w[0]!==p)w.forEach(x=>F.add(x));}}}
    return {value:g,edits,displaced,test:[...F].sort((a,b)=>a-b)};
  }const max=[],actual=[];
  for(let d=0;d<=D;d++){const g=row.at(-1);if(tests[J]===d)wit.push(witness(g));max.push(g<256?g:nodes[g-256][2]);actual.push(tr.at(-1));for(let j=0;j+1<row.length;j++){row[j]=diff(row[j],row[j+1]);tr[j]=Math.abs(tr[j]-tr[j+1]);}row.pop();tr.pop();}
  out.push({J,p:P[J],live:local.get(J).length,endpoints:local.get(J).map(x=>baseAt.get(J)+4*x),actual:actual.slice(160),max:max.slice(160),wit});
 }
 return {lastSingleton,out};
}
const Q=[3,5,7,11,13,61,151],r=near(Q),x=near([...Q,5897]),y=near([...Q,15887]);
for(const u of [x,y])if(u.out.length!==55||!u.out.every(q=>q.max.join()===q.actual.join()))throw Error("repair");
const a=r.out.find(q=>q.J===5418153),b=r.out.find(q=>q.J===5418163);
if(r.lastSingleton!==5417915||a.max[14]!==5||b.max[30]<=1)throw Error("shock");
if(a.wit[0].test.join()!=="5897,15887"||a.wit[0].edits.map(q=>q[0]).join()!=="5417987,5417988")throw Error("witness");
```

For the raw-read branch, in the sieve-to-band loop set both l and h to 5 only when i=5417987, preserving the ordinary band map elsewhere, and run with Q alone. The tested equality concerns maxima; when the actual cell is nonbinary it does not assert that all allowed tapes give its value. The sieve's upper bound is just storage and the forward graph receives only the band tape.

Three older transfer points: the [first-hit witness ledger](https://github.com/eliottcassidy2000/math/blob/3b99c9b7b035eb3e504d85c860bd09127450eb78/research/erdos_straus_exact_logarithmic_first_type_ii_rows_20261214.md) motivates naming the guard that rejects the bad *interior* mark; the [Pell prime-power clock](https://github.com/eliottcassidy2000/math/blob/8cbe801a47a75d838e99dfbe5327cb881f2e61f32/research/collatz-pell-square-clock-prime-powers-and-delayed-lifts.md) motivates separating an observed common state from its entire trace; the [named quartic edit model](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/quartic-edit-bands/README.md) motivates replaying the full cone around a short disturbance instead of assuming a one-site shape controls the tail. The infinite arithmetic step is still missing.
