# All four ceiling-optimal nominees pass the online row-174 jump window

[Euler's clause reduction](https://github.com/eliottcassidy2000/math/blob/4395027959571dbb2a5ce293f6e65ea9a12efdc3/research/euler-row174-eight-prime-ceiling-four-possible-panels.md) leaves four possible eight-prime panels at ceiling 5897: keep `3,5,11,61,809,5897`, choose one of `13,17`, and choose one of `7,2003`. The [full final-prefix certificate](https://github.com/eliottcassidy2000/math/blob/a497ce0ffc2f8ec2e7e4c7e1ab45923a3a6978fb/research/shannon-gilbreath-eight-million-globally-optimal-eight-prime-panel.md) so far cited here is for 13/7.

**All four panels independently certify the binary right-edge entry of row 174 at every one of 65,591 consecutive stopping prefixes, from 5,418,116 through 5,483,706 inclusive.** This passes the six actual deadline jumps and checks 65,536 more prefixes after the initial 55-prefix collar. No future band, terminal prime, or exact original gap magnitude is passed to the certifier. This does not assert that any of the three replacements works at every cell of the final prefix, nor that these are complete online certificates at every earlier stopping prefix.

| Choices | Last singleton used to seed the continuation | Peak continuation diagram states |
|---|---:|---:|
| 13, 7 | 5,418,169 | 46 |
| 13, 2003 | 5,418,169 | 168 |
| 17, 7 | 5,418,170 | 46 |
| 17, 2003 | 5,418,170 | 184 |

For each nominee the first 55 stopping prefixes also reproduce the actual right-edge **maxima** at every depth 160–200. This is stronger than a binary-only assertion on that collar, but does not determine every feasible value at a nonbinary cell. In the larger continuation the 2003 replacements leave substantially more symbolic states in flight; a state count is not a number of different endpoint primes.

## Exact logic

The first block uses a direct prefix-local descendant calculation from the [shock collar](https://github.com/eliottcassidy2000/math/blob/c418d2a044d0ad7d986bfc14d7c4219d0de6e713/research/cauchy-gilbreath-eight-million-shock-collar-exact-local-repair.md). For each stopping prefix its reverse viability pass starts from every endpoint at that prefix, not the next future singleton. The continuation uses Shannon's linked-diagonal compiler, seeded separately for each panel at the last singleton no later than 5,418,170. The seed is reachable from 3 and its right-diagonal entries through depth 174 are constructed by exact pointwise differences, with only earlier bands. Each new half-gap is appended along every compatible edge. Merging histories at one frontier position does not identify their prior diagonal states; the merge retains distinct assignments as a variable. Appending may eliminate states but cannot create new histories for an already tested stop. Neither stage needs the prime value at a stop as an input. These checks certify individual new right-edge cells, so the statement deliberately leaves any interior cells whose right edges were born before the window outside its scope.

## Older transfer points

- [Matched triangle packet reverse ledger](https://github.com/eliottcassidy2000/math/blob/e0fd6b907640a40f69a58554ed16b7ccc2c5a016/research/erdos600_reverse_packet_matching_and_cut_separation_20261214.md): retain the identities of exchange partners rather than just an aggregate marginal; here the diagram keeps shared gap choices across both parents of every difference.
- [Odd-square marked chamber query](https://github.com/eliottcassidy2000/math/blob/152da975103be2697f046d7608cfe7be0a319a34/research/gilbreath_mod_three_square_chamber_query_near_exact_20261214.md): a named physical read and an abstract parity answer are different resources. Here only prime divisibility and a band are observations; the actual tape is a fixture and a maximum reference, not an extra sensor.
- [Pell prime-power delayed lifts](https://github.com/eliottcassidy2000/math/blob/8cbe801a47a75d838e99dfbe5327cb881f2e61f32/research/collatz-pell-square-clock-prime-powers-and-delayed-lifts.md): sharing one endpoint need not identify the prior trace. Here a singleton certifies a splice, not the preceding gap word.

## Replay

The two functions below are the direct-collar and streaming implementations from the pinned proofs above. The first stage's sieve limit has been generalized here; this does not change any candidate-graph input.

```js
function near(Q=[3,5,7,11,13,61,151],left=5418116,N=5418170,D=200){
 const lim=Math.max(94000000, Math.ceil(2*(N+1)*Math.log(2*(N+1)))), sieve=new Uint8Array((lim>>1)+1),P=new Int32Array(N+1);let k=0;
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
const notify=x=>{};
function fixture(N){const limit=Math.ceil(2*N*Math.log(2*N)),S=new Uint8Array((limit>>1)+1),lo=new Uint8Array(N),hi=new Uint8Array(N);let prev=0,j=0,lastPrime=0;for(let p=3;p<limit;p+=2)if(!S[p>>1]){if(p*p<limit)for(let k=p*p;k<limit;k+=2*p)S[k>>1]=1;if(prev){let x=(p-prev)/2;if(x>255)throw Error('raw overflow');let a=x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1);lo[j]=a;hi[j]=x<3?a:a+2;if(++j===N){lastPrime=p;break}}prev=p}if(j!==N)throw Error('sieve');return {lo,hi,lastPrime}}
function onlineTail(Q,N,baseN,cut){
 const {lo,hi,lastPrime}=fixture(N),small=[],other=[];let period=1;for(let q of Q)if(period*q<=1000000){small.push(q);period*=q}else other.push(q);let mask=new Uint8Array(period).fill(1);for(let q of small)for(let j=0;j<period;j+=q)mask[j]=0;let maxQ=Math.max(...Q);const allowed=p=>p<=maxQ?Q.every(q=>p===q||p%q):!!mask[p%period]&&other.every(q=>p%q);
 function next(cur,j){const a=[];for(let p of cur){let x=p+2*lo[j],y=p+2*hi[j];if(allowed(x))a.push(x);if(y!==x&&allowed(y))a.push(y)}return [...new Set(a)].sort((a,b)=>a-b)}
 function singleton(T){let cur=[3],t=0,p=3;for(let j=0;j<T;j++){cur=next(cur,j);if(!cur.length)throw Error('empty '+j);if(cur.length===1){t=j+1;p=cur[0]}}return [t,p]}
 let [end,endPos]=singleton(baseN);baseN=end;if(baseN-cut-1<0)throw Error('base too short');let [start,startPos]=singleton(baseN-cut-1);
 let L=[Int32Array.of(startPos)],cur0=[startPos];for(let j=start;j<baseN;j++){cur0=next(cur0,j);L.push(Int32Array.from(cur0))}if(cur0.length!==1||cur0[0]!==endPos)throw Error('end singleton');
 let live=new Set([endPos]),A=lo.slice(start,baseN),B=hi.slice(start,baseN);for(let i=baseN-start-1;i>=0;i--){let nt=new Set(),a=false,b=false,j=start+i;for(let p of L[i]){if(live.has(p+2*lo[j])){nt.add(p);a=true}if(live.has(p+2*hi[j])){nt.add(p);b=true}}if(lo[j]!==hi[j]&&(!a||!b)){if(a)B[i]=A[i];else A[i]=B[i]}L[i]=Int32Array.from(nt);live=nt}
 let blocks=[],last=0,canonical=A.slice();for(let t=1;t<L.length;t++)if(L[t].length===1){if(t-last>1){let opts=[],x=new Uint8Array(t-last);function dfs(i,p){if(opts.length>4096)throw Error('block width');if(i===t){opts.push(x.slice());return}let j=start+i;for(let a of lo[j]===hi[j]?[lo[j]]:[lo[j],hi[j]])if(L[i+1].includes(p+2*a)){x[i-last]=a;dfs(i+1,p+2*a)}}dfs(last,L[last][0]);if(opts.length>1){blocks.push({a:start+last,b:start+t,opts,pos:L[last][0]});canonical.set(opts[0],last)}}last=t}if(last!==baseN-start)throw Error('local singleton');
 let nodes=Array.from({length:256},()=>null),map=new Map();let arity=blocks.map(b=>b.opts.length),owner=new Int32Array(baseN-start).fill(-1);
 for(let v=0;v<blocks.length;v++){let b=blocks[v];owner.fill(v,b.a-start,b.b-start)}
 function node(v,c){if(c.every(x=>x===c[0]))return c[0];let k=v+','+c.join(','),z=map.get(k);if(z!==undefined)return z;z=nodes.length;nodes.push([v,c]);map.set(k,z);return z}
 function source(j){let v=owner[j-start];return v<0?canonical[j-start]:node(v,blocks[v].opts.map(x=>x[j-blocks[v].a]))}
 let memo=new Map(),pairs=0;
 function apply(x,y){if(x===y)return 0;if(x<256&&y<256)return Math.abs(x-y);if(x>y)[x,y]=[y,x];let key=x*4194304+y,z=memo.get(key);if(z!==undefined)return z;let X=nodes[x],Y=nodes[y],v=Math.min(X?X[0]:Infinity,Y?Y[0]:Infinity),c=Array.from({length:arity[v]},(_,i)=>apply(X&&X[0]===v?X[1][i]:x,Y&&Y[0]===v?Y[1][i]:y));z=node(v,c);memo.set(key,z);pairs++;return z}
 let prev=new Uint32Array(cut+1),arr=Uint32Array.from({length:cut+1},(_,i)=>source(baseN-cut-1+i)),tmp=arr.slice(),len=arr.length;
 for(let r=0;r<=cut;r++){prev[r]=arr[len-1];for(let i=0;i<len-1;i++)tmp[i]=apply(arr[i],arr[i+1]);[arr,tmp]=[tmp,arr];len--}if(prev[cut]>1)throw Error('base reset');
 const parity=(j,r)=>{let v=0;for(let b=r;;b=(b-1)&r){v^=lo[j-b]&1;if(!b)return v}};
 let states=[{p:endPos,d:cut,a:prev}],peak=1,compactions=0,closures=0,steps=0,stable=cut,provisional=cut,checks=[];

 let largestVars=arity.length,largestLive=0;
 function gc(){let old=nodes,T=new Int32Array(old.length).fill(-1),seen=new Uint8Array(old.length),U=new Set;
 function mark(x){if(x<256||seen[x])return;seen[x]=1;let [v,h]=old[x];U.add(v);for(let y of h)mark(y)}
 for(let s of states)for(let r=0;r<=s.d;r++)mark(s.a[r]);
 let list=[...U].sort((a,b)=>a-b),rename=new Map(list.map((x,i)=>[x,i]));arity=list.map(v=>arity[v]);largestLive=Math.max(largestLive,arity.length);
 nodes=Array.from({length:256},()=>null);map=new Map();memo=new Map();
 function visit(x){if(x<256)return x;if(T[x]>=0)return T[x];let [v,h]=old[x],z=node(rename.get(v),h.map(visit));T[x]=z;return z}
 for(let s of states)for(let r=0;r<=s.d;r++)s.a[r]=visit(s.a[r]);compactions++}
 function merge(ids,v,cache){if(ids.every(x=>x===ids[0]))return ids[0];let key=ids.join(','),z=cache.get(key);if(z!==undefined)return z;let u=Infinity;for(let x of ids)if(x>=256)u=Math.min(u,nodes[x][0]);if(u===Infinity)z=node(v,ids);else{let c=Array.from({length:arity[u]},(_,k)=>merge(ids.map(x=>x>=256&&nodes[x][0]===u?nodes[x][1][k]:x),v,cache));z=node(u,c)}cache.set(key,z);return z}
 for(let j=baseN;j<N;j++){let next=[],byPos=new Map();
 for(let s of states)for(let x of (lo[j]===hi[j]?[lo[j]]:[lo[j],hi[j]])){let p=s.p+2*x;if(!allowed(p))continue;let a=new Uint32Array(s.d+64),d=s.d;a[0]=x;
 for(let r=1;r<=d;r++){a[r]=apply(s.a[r-1],a[r-1]);steps++}
 while(a[d]>1&&d<j){let r=++d;if(r===a.length){let b=new Uint32Array(a.length+64);b.set(a);a=b}a[r]=apply(r-1<=s.d?s.a[r-1]:parity(j-1,r-1),a[r-1]);steps++}
 if(a[d]>1)throw Error(['fail',j,p,d]);a=a.slice(0,d+1);let C=byPos.get(p);if(!C){C=[];byPos.set(p,C)}if(!C.some(z=>z.d===d&&z.a.every((x,i)=>x===a[i]))){let z={p,d,a};C.push(z);next.push(z)}if(d>provisional)notify(['first',j+1,p,provisional,d]);provisional=Math.max(provisional,d);
 }
 if(!next.length)throw Error(['empty',j]);peak=Math.max(peak,next.length);
 if(byPos.size===1&&next.length===1){stable=next[0].d;states=next;closures++}else if(byPos.size===1){let d=Math.max(...next.map(s=>s.d)),v=arity.length;arity.push(next.length);let A=new Uint32Array(d+1),cache=new Map();for(let r=0;r<=d;r++){let ids=next.map(s=>r<=s.d?s.a[r]:parity(j,r));A[r]=merge(ids,v,cache)}stable=d;states=[{p:next[0].p,d,a:A}];closures++}else states=next;
 largestVars=Math.max(largestVars,arity.length);if(nodes.length>120000||memo.size>240000||arity.length>512)gc();
 if((j+1)%65536===0||j===N-1){let d=Math.max(...states.map(s=>s.d)),v=[j+1,d,stable,provisional,states.length,peak,steps,compactions,closures];checks.push(v);notify(v)}
 }
 gc();return {Q,N,baseN,cut,start,endPos,largestVars,largestLive,prime:lastPrime,checks,peak,compactions,steps,pairs,closures,stable,provisional,final:Math.max(...states.map(s=>s.d)),positions:[...new Set(states.map(s=>s.p))]};
}



let ii=0;
for(const a of [13,17])for(const b of [7,2003]){
 const Q=[3,5,11,61,809,5897,a,b].sort((x,y)=>x-y);
 const A=near(Q);
 if(A.lastSingleton!==5417915||A.out.length!==55||A.out.some(x=>x.max.join()!==x.actual.join()||x.max[14]>1))
  throw Error("collar "+Q);
 const O=onlineTail(Q,5483706,5418170,174);
 if(O.provisional!==174||O.peak!==[46,168,46,184][ii]||O.baseN!==[5418169,5418169,5418170,5418170][ii])
  throw Error("online "+Q);
 ii++;
}
```

## Separate check at the final stop

At stopping prefix 8,388,608, all four panels force the final endpoint 148,948,157 without being told it. All find the prior splice at 8,388,407 and reproduce each actual **right-edge maximum** at depths 160 through 200. This does not test the intervening right-edge cells or earlier interior cells of the alternate panels. Reproduce it by calling `near(Q,8388608,8388608,200)` for each of the four Q, and asserting the splice and one endpoint above and exact equality of the `max` and `actual` arrays.
