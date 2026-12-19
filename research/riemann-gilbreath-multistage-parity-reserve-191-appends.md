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
