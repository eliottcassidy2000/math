# The original eight prime tests certify every doubled prefix at row 238

With Q={3,5,7,11,13,61,809,5897}, original two-value half-gap bands and starting prime 3, **every prefix with a row 238 through 16,777,216 half-gaps is binary at row 238**. No future bands, exact magnitudes, or endpoint are supplied. The endpoint is forced to **310,248,343**. The actual consecutive-prime tape is among the allowed tapes and [Weil's row-237 literal witness](https://github.com/eliottcassidy2000/math/blob/a5edeb9ec85fbb94cb7ed8d2145299e7eeaeb477/research/weil-gilbreath-sixteen-million-actual-sharp-row238.md) shows the depth is sharp. No minimum number of prime tests is claimed at the doubled cutoff.

This extends [Erdős's zero-delay row-174 certificate through 8,388,608 gaps](https://github.com/eliottcassidy2000/math/blob/8f1104324e219c1c00a11b5f28012a0d5bfa43cf/research/erdos-gilbreath-eight-optimal-primes-zero-delay-row174.md), and upgrades [Gauss's jump window](https://github.com/eliottcassidy2000/math/blob/4a45d7801f8d639c7224ac5bb09448b7fb4ce932/research/gauss-gilbreath-row238-eight-prime-zero-delay-jump-window.md) to the whole doubled tape. [Neményi's all-prime-powers result](https://github.com/eliottcassidy2000/math/blob/c56507660f53643651148e33388d680a14a0d7c1/research/nemenyi-gilbreath-sixteen-million-all-prime-powers-row238-online.md) is independent and checks a different language: the sparse eight-test panel admits many composites with distinct prime factors that the prime-power model rejects.

## Exact sparse-diagonal replay

Start at the already verified layer 8,388,608, with the Q-forced position and collar from the last earlier singleton, layer 8,388,369. Initialize the order-238 right diagonal from all compatible closed choices within the collar. On an append retain **all** surviving extensions, including histories that will later die. A singleton position permits merging histories along a new independent block variable. Within a diagonal, binary entries have known common parity because the bands preserve parity and |a−b|≡a+b mod2. The reduced diagram therefore represents a binary entry by an ordinary constant; every nonconstant entry has at least one nonbinary completion.

For each state store only the diagonal through its last possibly nonbinary entry h. Higher entries are recovered on demand from Pascal parity. After appending, once all possibly nonbinary old inputs have been consumed and the new entry is binary, every deeper new entry is binary too. No values are approximated. This avoids reconstructing a deep binary suffix at every append and makes zero-delay checking much cheaper than a uniform dense diagonal. Inductively the only new order-238 cell is the one ending at the new append; earlier cells were certified at their own stops. The leading rows below 238 of the actual fixture, or of any compatible history through that point, are already covered by the earlier eight-prime leading-wall check; no extrapolation beyond the stated prefix is used.

| New half of tape | Exact result |
|---|---:|
| Surviving (diagonal, band choice) transitions examined | 13,225,651 |
| Exact difference operations | 382,183,707 |
| Binary-tail operations omitted | 2,765,521,231 |
| Peak live history records | 182 |
| Deepest possibly nonbinary right-edge entry | 237 |
| Final endpoint | 310,248,343 |

The diagonal depths 8, 8, 47, 20, 59, 17, 30, 23 at the successive million-block checkpoints describe the *right edge at those stops*, not the smallest binary row of the whole prefix. The latter is already forced to be 238 at the sharp actual witness.

Compiler adapted from [Shannon's initialized eight-prime replay](https://github.com/eliottcassidy2000/math/blob/a497ce0ffc2f8ec2e7e4c7e1ab45923a3a6978fb/research/shannon-gilbreath-eight-million-globally-optimal-eight-prime-panel.md); the optimization is extending the exact short-diagonal idea to the shared-history decision diagram. The proof still has a finite cutoff; it is not an infinite Gilbreath proof.

```js

function fixture(N){const limit=350000000,S=new Uint8Array((limit>>1)+1),lo=new Uint8Array(N),hi=new Uint8Array(N);let prev=0,j=0,lastPrime=0;for(let p=3;p<limit;p+=2)if(!S[p>>1]){if(p*p<limit)for(let k=p*p;k<limit;k+=2*p)S[k>>1]=1;if(prev){let x=(p-prev)/2;if(x>255)throw Error('raw overflow');let a=x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1);lo[j]=a;hi[j]=x<3?a:a+2;if(++j===N){lastPrime=p;break}}prev=p}if(j!==N)throw Error('sieve');return {lo,hi,lastPrime}}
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
 function apply(x,y){if(x===y)return 0;if(x<256&&y<256)return Math.abs(x-y);if(x>y)[x,y]=[y,x];if(y>=4194304)throw Error('memo address overflow');let key=x*4194304+y,z=memo.get(key);if(z!==undefined)return z;let X=nodes[x],Y=nodes[y],v=Math.min(X?X[0]:Infinity,Y?Y[0]:Infinity),c=Array.from({length:arity[v]},(_,i)=>apply(X&&X[0]===v?X[1][i]:x,Y&&Y[0]===v?Y[1][i]:y));z=node(v,c);memo.set(key,z);pairs++;return z}
 let prev=new Uint32Array(cut+1),arr=Uint32Array.from({length:cut+1},(_,i)=>source(baseN-cut-1+i)),tmp=arr.slice(),len=arr.length;
 for(let r=0;r<=cut;r++){prev[r]=arr[len-1];for(let i=0;i<len-1;i++)tmp[i]=apply(arr[i],arr[i+1]);[arr,tmp]=[tmp,arr];len--}if(prev[cut]>1)throw Error('base reset');
 const parity=(j,r)=>{let v=0;for(let b=r;;b=(b-1)&r){v^=lo[j-b]&1;if(!b)return v}};

 let h0=-1;for(let r=0;r<=cut;r++)if(prev[r]>1)h0=r;
 let states=[{p:endPos,d:h0,a:prev.slice(0,h0+1)}],peak=1,compactions=0,closures=0,steps=0,stable=cut,provisional=cut,checks=[];
 let largestVars=arity.length,largestLive=0;
 function gc(){let old=nodes,T=new Int32Array(old.length).fill(-1),seen=new Uint8Array(old.length),U=new Set;
 function mark(x){if(x<256||seen[x])return;seen[x]=1;let [v,h]=old[x];U.add(v);for(let y of h)mark(y)}
 for(let s of states)for(let r=0;r<=s.d;r++)mark(s.a[r]);
 let list=[...U].sort((a,b)=>a-b),rename=new Map(list.map((x,i)=>[x,i]));arity=list.map(v=>arity[v]);largestLive=Math.max(largestLive,arity.length);
 nodes=Array.from({length:256},()=>null);map=new Map();memo=new Map();
 function visit(x){if(x<256)return x;if(T[x]>=0)return T[x];let [v,h]=old[x],z=node(rename.get(v),h.map(visit));T[x]=z;return z}
 for(let s of states)for(let r=0;r<=s.d;r++)s.a[r]=visit(s.a[r]);compactions++}
 function merge(ids,v,cache){if(ids.every(x=>x===ids[0]))return ids[0];let key=ids.join(','),z=cache.get(key);if(z!==undefined)return z;let u=Infinity;for(let x of ids)if(x>=256)u=Math.min(u,nodes[x][0]);if(u===Infinity)z=node(v,ids);else{let c=Array.from({length:arity[u]},(_,k)=>merge(ids.map(x=>x>=256&&nodes[x][0]===u?nodes[x][1][k]:x),v,cache));z=node(u,c)}cache.set(key,z);return z}

 let attempts=0,skipped=0,maxHot=h0;
 for(let j=baseN;j<N;j++){let next=[],byPos=new Map();
 for(let s of states)for(let x of (lo[j]===hi[j]?[lo[j]]:[lo[j],hi[j]])){
  let p=s.p+2*x;if(!allowed(p))continue;attempts++;
  let a=[x],h=x>1?0:-1,r=1;
  for(;r<=cut;r++){if(r>s.d+1&&a[r-1]<=1)break; a[r]=apply(r-1<=s.d?s.a[r-1]:parity(j-1,r-1),a[r-1]);steps++;if(a[r]>1)h=r;}
  if(h===cut)throw Error(JSON.stringify({j:j+1,p,right:a[cut],hot:h,settled:states.length}));skipped+=cut+1-r;maxHot=Math.max(maxHot,h);
  a.length=h+1;
  let C=byPos.get(p);if(!C){C=[];byPos.set(p,C);}if(!C.some(z=>z.d===h&&z.a.every((x,i)=>x===a[i]))){let z={p,d:h,a};C.push(z);next.push(z);}
 }
 if(!next.length)throw Error(['empty',j]);peak=Math.max(peak,next.length);
 if(byPos.size===1&&next.length===1){states=next;closures++;}
 else if(byPos.size===1){
  let d=Math.max(...next.map(s=>s.d)),v=arity.length;arity.push(next.length);let A=new Uint32Array(d+1),cache=new Map();
  for(let r=0;r<=d;r++){let ids=next.map(s=>r<=s.d?s.a[r]:parity(j,r));A[r]=merge(ids,v,cache)}
  states=[{p:next[0].p,d,a:A}];closures++;
 }else states=next;
 largestVars=Math.max(largestVars,arity.length);if(nodes.length>120000||memo.size>240000||arity.length>512)gc();
 if((j+1)%1048576===0||j===N-1){let d=Math.max(...states.map(s=>s.d)),v=[j+1,d,stable,provisional,states.length,peak,steps,compactions,closures];checks.push(v);notify(v)}
 }
 gc();return {attempts,skipped,maxHot,Q,N,baseN,cut,start,endPos,largestVars,largestLive,prime:lastPrime,checks,peak,compactions,steps,pairs,closures,stable,provisional,final:Math.max(...states.map(s=>s.d)),positions:[...new Set(states.map(s=>s.p))]};
}



const notify=()=>{};
const R=onlineTail([3,5,7,11,13,61,809,5897],16777216,8388608,238);
if(R.baseN!==8388608||R.start!==8388369||R.endPos!==148948157||
 R.positions.join()!=="310248343"||R.maxHot!==237||R.attempts!==13225651||
 R.steps!==382183707||R.skipped!==2765521231||R.peak!==182)throw Error(JSON.stringify(R));
```
