# Unrestricted parity renewals certify 248 capped appends at 299,903

At the consecutive-prime checkpoint 299,903, **every** list of 248 future half-gaps in [0,64] stays cold at every ordered prime-2 apex. The [191-append certificate](./riemann-gilbreath-multistage-parity-reserve-191-appends.md) retains the original parity word but restricts each intermediate count to code codimension ≤5. The [half-split min-plus recursion](https://github.com/eliottcassidy2000/abstract-structures/blob/45029df2b68d88129234201d866407a0dd70194f/abstract-concepts/gilbreath-nondyadic-ordered-pulse-reserve-min-plus.md) removes this restriction. The optimum is 248 **within this strip-price/parity-reserve certificate**, not necessarily the true worst case.

One maximizing schedule is **7,15,15,1, followed by twelve 15s, then 30**. After the first 218 appends the newest edge is binary from relative depth 22,521, and its exact parity lower bound up to its end is 1,476 ones. The final batch costs 1,456, so every one of its 30 apices is binary. Relative depths are measured from the original suffix's start at absolute depth 8.

## Why the finite optimization is exhaustive for this certificate

At total s, retain the *earliest* certified depth a at which the newest edge has become binary. This dominates later depths at the same s: the inverse-parity law against the old word is identical, and a larger interval has a weakly larger minimum number of ones over the same possible boundary phases. The minimum pulse count on [a,b) is therefore monotone in b. Binary-search the earliest cutoff paying the next batch price, then keep the smaller of the cutoffs that reach its new total. This is a shortest-cutoff dynamic program, not a greedy choice of batches.

There is no assumption that the true future inputs attain every inverse phase. Taking the minimum over all algebraic phases is safe. For evaluating that minimum, at period M=2t: if s≤t the two halves must coincide and satisfy the smaller kernel; if s>t their XOR must satisfy the kernel at order s−t. Fold their costs exactly by minimization over the two bit pairs with the requisite XOR. The operation count is linear in M per interval. The original word has 25,979 bits in the known binary suffix.

The replay searches every intermediate total through 256. At every reachable total, also test the best possible *final* batch without restricting its endpoint to 256. None reaches 249. In particular there cannot be an unchecked transition from an intermediate total ≤256 to one >256, so the bound is exact within this framework, even without the search cap. Different integer cooling bounds or restrictions on realizable phases can change this optimum. This is a finite checkpoint statement, not proof of eventual cooling on consecutive primes.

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
if(true){
 const pre=new Uint32Array(V.length+M),sig=new Uint32Array(M);
 for(let i=0;i<V.length;i++)pre[i+M]=pre[i]+V[i];

 f[s]={M,d,pre,sig,len:V.length};
}
const W=[0];for(const x of V)W.push(W.at(-1)^x);V=W;}
function kernel(s,C0,C1){
const M=C0.length;
if(s===M){let z=0;for(let i=0;i<M;i++)z+=Math.min(C0[i],C1[i]);return z}
if(s===0){let z=0;for(const x of C0)z+=x;return z}
const t=M/2,c0=new Int32Array(t),c1=new Int32Array(t);
for(let i=0;i<t;i++){const j=i+t,a=C0[i],b=C1[i],c=C0[j],d=C1[j];
if(s<=t){c0[i]=a+c;c1[i]=b+d;}
else {c0[i]=Math.min(a+c,b+d);c1[i]=Math.min(a+d,b+c);}}
return kernel(s<=t?s:s-t,c0,c1)}
function count(s,a,b){
const {M,pre}=f[s];if(!s)return pre[b]-pre[a];
const C0=new Int32Array(M),C1=new Int32Array(M);
for(let i=0;i<M;i++){
const p=a+((i-a)%M+M)%M,t=b+((i-b)%M+M)%M;
const k=(t-p)/M,w=pre[t]-pre[p];C0[i]=w;C1[i]=k-w;
}
return kernel(s,C0,C1);}
const S=Object.keys(f).map(Number),cut={0:0},hist={0:[]};let best=[];
for(let s of S){if(cut[s]===undefined)continue;
const a=cut[s], reserve=count(s,a,f[s].len);let k=0;while(price(k+1)<reserve)k++;
best.push({s,a,reserve,k,total:s+k,hist:hist[s]});
for(const t of S){if(t<=s)continue;const k=t-s,c=price(k);if(count(s,a,n)<=c)continue;let l=a,r=n;while(r-l>1){let m=(l+r)>>1;if(count(s,a,m)>c)r=m;else l=m;}
if(cut[t]===undefined||r<cut[t]){cut[t]=r;hist[t]=[...hist[s],[k,r,count(s,a,r),c]];}}
}
return {n,D,best:best.sort((a,b)=>b.total-a.total).slice(0,10)};}
const audit=find(); if(audit.best[0].total!==248)throw Error(JSON.stringify(audit)); console.log(audit.best[0]);

```
