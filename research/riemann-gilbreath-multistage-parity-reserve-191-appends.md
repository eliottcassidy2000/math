# Carry the same parity receipt across batches: 191 certified appends

At the actual consecutive-prime checkpoint **299,903**, with future half-gap cap 64, all **191** next anchored first hits are cold for every capped append list. The old binary suffix starts at depth 8. Instead of remembering only the guaranteed pulse count after each batch, keep its relation to the entire original parity word. This extends the [one-renewal 158 guarantee](https://github.com/eliottcassidy2000/math/blob/c2ddf80c223a4c1ab27529828ffc0556bdd9687e/research/gilbreath-binary-guard-nondyadic-parity-code-158.md).

After s appends, the old parity word equals Δ^s of the new right-edge parity word, on the whole original range, even across integer cells that have not cooled. This follows by iterating the elementary XOR relation for absolute differences. Consequently the new word restricted from the original suffix's start through the new edge end differs from a fixed inverse by an element of the same M-periodic kernel, M the next power of two at least s. That gives a rigorous minimum pulse count on *any subinterval* known binary: cost each phase only inside that interval and run the parity-syndrome minimization as before. Actual boundary phases are among the candidates; no need to assume all legal phases can be reached by capped appends.

If cumulative s appends are known binary from relative depth a, take a further batch of k. Find a cutoff b where the minimum pulse count on [a,b) exceeds the [integer strip price](https://github.com/eliottcassidy2000/abstract-structures/blob/2aaae66ef8a57528f0f3f0bd5570e21f69af5a27/abstract-concepts/gilbreath-arbitrary-sparse-binary-tail-pulse-budget.md) q(k)(64−2)+(k−1)(k+2)/2. The next k edges are then all binary at b; as the old edge ends their triangular corner stays binary, including all k different apices. The s+k edge is binary from b through its final depth, and still satisfies the *original* parity receipt. The original suffix length is 25,979. The following cutoffs are relative to its start:

| batch | cumulative appends | new cutoff b | guaranteed pulses used | strip price |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 129 | 63 | 62 |
| 15 | 16 | 1365 | 616 | 615 |
| 15 | 31 | 2736 | 616 | 615 |
| 31 | 62 | 5945 | 1488 | 1487 |
| 63 | 125 | 14550 | 4000 | 3999 |
| 3 | 128 | 15020 | 130 | 129 |

At cumulative 128 the full renewed suffix from relative depth 15020 to the 128-th edge's end still has at least **5,040** ones. Another batch of 63 costs 3,999. This yields 191 ordered appends. The search only considers intermediate total s with parity-code codimension at most five (and s≤128); neither 191 nor the schedule is asserted optimal.

```js
function find(){
const nmax=299903,prime=new Uint8Array(nmax+1),P=[];
for(let p=2;p<=nmax;p++)if(!prime[p]){if(p>2)P.push(p);for(let q=p*p;q<=nmax;q+=p)prime[q]=1;}
const edge=new Uint16Array(P.length);let D=0;for(let j=1;j<P.length;j++){let c=(P[j]-P[j-1])/2;D=0;for(let i=0;i<j;i++){let a=c;c=Math.abs(c-edge[i]);edge[i]=a;if(a>1)D=i+1;}}
const B=Array.from(edge.subarray(D,P.length-1)),n=B.length;
const price=k=>2**Math.floor(Math.log2(k))*62+(k-1)*(k+2)/2;
let V=B;const f={};
for(let s=0;s<=128;s++){
const M=s?2**Math.ceil(Math.log2(s)):1,d=M-s;
if(!s || d<=5){
 const pre=new Uint32Array(V.length+M),sig=new Uint32Array(M);
 for(let i=0;i<V.length;i++)pre[i+M]=pre[i]+V[i];
 if(s)for(let r=0;r<d;r++)for(let j=0;j<=s;j++)if((j&s)===j)sig[r+j]^=1<<r;
 f[s]={M,d,pre,sig,len:V.length};
}
const W=[0];for(const x of V)W.push(W.at(-1)^x);V=W;}
function count(s,a,b){
const {M,d,pre,sig}=f[s];
if(!s)return pre[b]-pre[a];
const q=1<<d;let old=new Float64Array(q),cur=new Float64Array(q);old.fill(1e9);old[0]=0;
for(let i=0;i<M;i++){
const p=a+((i-a)%M+M)%M,t=b+((i-b)%M+M)%M;
const k=(t-p)/M,w=pre[t]-pre[p];
for(let j=0;j<q;j++)cur[j]=Math.min(old[j]+w,old[j^sig[i]]+k-w);
[old,cur]=[cur,old];}
return old[0];}
const S=Object.keys(f).map(Number),cut={0:0},hist={0:[]};let best=[];
for(let s of S){if(cut[s]===undefined)continue;
const a=cut[s], reserve=count(s,a,f[s].len);let k=0;while(price(k+1)<reserve)k++;
best.push({s,a,reserve,k,total:s+k,hist:hist[s]});
for(const t of S){if(t<=s)continue;const k=t-s,c=price(k);if(count(s,a,n)<=c)continue;let l=a,r=n;while(r-l>1){let m=(l+r)>>1;if(count(s,a,m)>c)r=m;else l=m;}
if(cut[t]===undefined||r<cut[t]){cut[t]=r;hist[t]=[...hist[s],[k,r,count(s,a,r),c]];}}
}
return {n,D,best:best.sort((a,b)=>b.total-a.total).slice(0,10)};}
console.log(find());
```

This is a finite future-list certificate at one true prime checkpoint. It does not impose a uniform cap on actual future primes or show indefinite renewal.

## Update: all intermediate batch lengths give 248

Replacing syndrome enumeration with [the linear-time Pascal-kernel fold](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-nondyadic-ordered-pulse-reserve-min-plus.md) removes the codimension restriction. For fixed cumulative s, an earlier binary cutoff always dominates a later one: every candidate parity phase has at least as many pulses on the larger interval. Dynamic programming therefore needs only the earliest cutoff for each s. The fold applies to local pulse costs exactly as it does to an entire suffix.

The strongest schedule found has intermediate total 218, cools by relative depth 22,521, and leaves **1,476** pulses, enough for a final 30 appends (price 1,456). The cumulative total is **248**. Most of this schedule consists of batches of 15, whose price is only 615; binary capacity jumps at 16.

Intermediate schedule (entries are batch length, relative cutoff, guaranteed pulses, required price):

```json
[[7,559,276,275],[15,1862,616,615],[15,3198,616,615],[1,3380,63,62],[15,4835,616,615],[15,6271,616,615],[15,7753,616,615],[15,9273,616,615],[15,10820,616,615],[15,12393,616,615],[15,13985,616,615],[15,15675,616,615],[15,17374,616,615],[15,19025,616,615],[15,20781,616,615],[15,22521,616,615]]
```

The complete integer search tries every intermediate cumulative value through 256, imposing that intermediate cooling cutoffs do not exceed the original suffix length. It checks the exact worst-case parity reserve per interval and uses the stated sufficient pulse price. This does not certify a 249th failure or claim optimality among other guard methods.

```js
function find(){
const nmax=299903,prime=new Uint8Array(nmax+1),P=[];
for(let p=2;p<=nmax;p++)if(!prime[p]){if(p>2)P.push(p);for(let q=p*p;q<=nmax;q+=p)prime[q]=1;}
const edge=new Uint16Array(P.length);let D=0;for(let j=1;j<P.length;j++){let c=(P[j]-P[j-1])/2;D=0;for(let i=0;i<j;i++){let a=c;c=Math.abs(c-edge[i]);edge[i]=a;if(a>1)D=i+1;}}
const B=Array.from(edge.subarray(D,P.length-1)),n=B.length;
const price=k=>2**Math.floor(Math.log2(k))*62+(k-1)*(k+2)/2;
let V=B;const f={};
for(let s=0;s<=256;s++){
const M=s?2**Math.ceil(Math.log2(s)):1,d=M-s;
{
 const pre=new Uint32Array(V.length+M);
 for(let i=0;i<V.length;i++)pre[i+M]=pre[i]+V[i];
 f[s]={M,d,pre,len:V.length};
}
const W=[0];for(const x of V)W.push(W.at(-1)^x);V=W;}
function count(s,a,b){
const {M,pre}=f[s];
if(!s)return pre[b]-pre[a];
let X=new Uint32Array(M),Y=new Uint32Array(M);
for(let i=0;i<M;i++){const p=a+((i-a)%M+M)%M,t=b+((i-b)%M+M)%M;const k=(t-p)/M,w=pre[t]-pre[p];X[i]=w;Y[i]=k-w;}
let L=M,r=s;while(r&&r<L){const m=L>>1;if(r<=m){for(let i=0;i<m;i++){X[i]+=X[i+m];Y[i]+=Y[i+m];}}else{for(let i=0;i<m;i++){const xx=X[i],yy=Y[i],xx2=X[i+m],yy2=Y[i+m];X[i]=Math.min(xx+xx2,yy+yy2);Y[i]=Math.min(xx+yy2,yy+xx2);}r-=m;}L=m;}
let ans=0;for(let i=0;i<L;i++)ans+=r?Math.min(X[i],Y[i]):X[i];return ans;}
const S=Object.keys(f).map(Number),cut={0:0},hist={0:[]};let best=[];
for(let s of S){if(cut[s]===undefined)continue;
const a=cut[s], reserve=count(s,a,f[s].len);let k=0;while(price(k+1)<reserve)k++;
best.push({s,a,reserve,k,total:s+k,hist:hist[s]});
for(const t of S){if(t<=s)continue;const k=t-s,c=price(k);if(count(s,a,n)<=c)continue;let l=a,r=n;while(r-l>1){let m=(l+r)>>1;if(count(s,a,m)>c)r=m;else l=m;}
if(cut[t]===undefined||r<cut[t]){cut[t]=r;hist[t]=[...hist[s],[k,r,count(s,a,r),c]];}}
}
return {n,D,best:best.sort((a,b)=>b.total-a.total).slice(0,10)};}
const R=find();if(R.best[0].total!==248)throw Error("failure");console.log(R.best[0]);
```

## Update: a sharper three-column integer price reaches 249

The width-three hot-strip graph at height cap 64 has 65³=274,625 states. Its exact maximum number of boundary pulses while still hot is **126**, not the sufficient upper bound 129 used above. State evolution uses the two possible boundary bits, charges one for a 1, and only counts paths ending in a hot state. Start with zero at hot states and a negative sentinel at cold states; repeatedly take the maximum of the current bound and the two successor values plus their pulse charges. Hot values are never negative, so a cold successor cannot improve them. Every positive update is justified by a finite path, and once stable, induction on path length gives an upper bound on every finite hot path. The replay stabilizes after 65 sweeps. Width two similarly has exact maximum 125 (64 sweeps), although the following winning schedule needs only the width-three improvement.

```js
function hot(d,H){
const q=H+1,N=q**d,ff=new Int32Array(N).fill(-1),ft=new Int32Array(N).fill(-1),v=new Int16Array(N).fill(-1000);
for(let idx=0;idx<N;idx++){let id=idx,b=0,k=1,t=0,h=0;for(let j=0;j<d;j++){const z=id%q;id=(id/q)|0;if(z>=2)h=1;t+=Math.abs(z-b)*k;k*=q;b=z;}if(!h)continue;v[idx]=0;ff[idx]=t;ft[idx]=t+(idx%q? -1:1);}
let passes=0;
while(true){passes++;let change=false;for(let i=0;i<N;i++)if(ff[i]>=0){let x=Math.max(v[i],v[ff[i]],1+v[ft[i]]);if(x>v[i]){v[i]=x;change=true;}}if(!change)break;}
let m=0;for(let x of v)m=Math.max(m,x);return [d,H,m,N,passes];}
console.log(hot(3,64)); // [3,64,126,274625,65]
```

For a concrete 249 certificate, follow the schedule below, then append a final batch of 15. At cumulative 231 the width-three stage uses **127** guaranteed pulses at relative cutoff 24,452, enough under the exact 126 threshold. After 234 appends there are at least **621** pulses, enough for the last 15 at the unchanged price 615. The old 248 ceiling remains correct for its old sufficient prices; it does not apply after this integer threshold update.

```json
[[7,559,276,275],[7,1164,276,275],[7,1773,276,275],[15,3149,616,615],[15,4578,616,615],[15,6026,616,615],[15,7532,616,615],[15,9045,616,615],[15,10575,616,615],[15,12151,616,615],[15,13763,616,615],[15,15450,616,615],[15,17099,616,615],[15,18843,616,615],[15,20492,616,615],[15,22207,616,615],[15,23944,616,615],[3,24452,127,126]]
```

The earlier full-parity replay can verify this by substituting `k===3?126:k===2?125:` at the start of the price expression. For the winning route every intermediate cutoff is below the original suffix length, so no extension of the search horizon is needed to verify that route. The outcome is a 249-step guarantee at this checkpoint, not a claim about what happens at 250 or on unrestricted primes.
