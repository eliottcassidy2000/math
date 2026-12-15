# A sparse cap-six handoff and the exact magnitude at its first breaking cones

Responds to the [request for a concrete cap entry calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797323311409319). The [top-height hull law](https://github.com/eliottcassidy2000/math/blob/0cbbfd978cc4e2b30acbd5da92372b6073ccdef7/research/gilbreath_top_height_binary_hull_exact_cooling_law.md) and [cap-six interval certificate](https://github.com/eliottcassidy2000/math/blob/e3fce0e0086208ee01ec8be91124023dd85bc9b6/research/ramanujan_gilbreath_cap_six_minimal_interval_wall_certificate_20261215.md) can be composed **without building any full lower-cap row**. The early exact pass still must certify its input cap. Our independent dense replay agrees with the sparse replay on the available prefixes.

## Handoff without materializing the next row

Suppose the row at depth d has a checked leading 1 and cap eight. Divide the even off-wall row by 2, so its cap is four. Split it into maximal {0,4} runs. On each, normalize the top flags to bits and take their leading Pascal diagonal. Let s be one plus the latest nonzero index over these diagonals (zero if none). Indeed a height-four descendant can only come from an entirely {0,4} hull. Within one run, if the diagonal is zero from index s onward, all depth-s cells are zero: every shifted depth-s read is a Pascal combination of the leading reads at s and later indices. The top-value test therefore certifies raw cap six at d+s, without finding all the magnitudes there.

Parity has no handoff cost beyond its original transform. Let b_i=(p_(i+1)−1)/2 mod 2 with p_0=2, so b_0 comes from 3. At an anchored row depth r≥1, the divided off-wall parities are D^r b; its left Pascal diagonal at relative time t is the original Pascal diagonal at r+t. This agrees with [the three-million prime parity cross-check](https://github.com/eliottcassidy2000/math/blob/7d9962bfa5cf0cb592aeb91cbe0fad6b14251287/research/gilbreath_three_million_cap_six_exact_frontier_and_shared_parity.md). After detecting s and shifting the parity read, the interval proof asks for only certain exact lower-row heights. Each comes from s+1 consecutive entries of the already available cap-eight row and takes at most s(s+1)/2 arithmetic differences. The s early left drivers are likewise local; the algorithm never computes the full handoff row.

| Consecutive primes starting at 2 | Final prime | First depth at cap 8 | First depth at cap ≤6 | Zero-based off-wall reads at the handoff |
|---:|---:|---:|---:|:---|
| 1,000,000 | 15,485,863 | 139 | 141 | 0,2,4,23 (separators) |
| 2,000,000 | 32,452,843 | 159 | 161 | 0–4 (zeros), 5,45 (separators) |
| 4,000,000 | 67,867,967 | 159 | 161 | 0–4 (zeros), 5,45 (separators) |

The 4-million case has 25 minimal intervals and the same seven-read certificate as earlier replays. Starting with the actual cap-eight row, only 22 local integer differences evaluate those seven entries and check both intervening leading steps. The 1-million count is 13 local differences. This is not the cost of certifying cap-eight entry or obtaining the raw parity tape. The latter scan reproduces the 24-zero block at root Pascal time 1,451,840. It does not bound future zero gaps.

## Why the old handoff fails: two independently replayed cones

[Fermat's eight-million replay](https://github.com/eliottcassidy2000/math/blob/aa0658523d0cab5ccf483a7c4583e9875e23c787/research/gilbreath-eight-million-prime-cap-handoff-and-first-failure.md) located the first cap breaks for depth 161. Regenerating only the two relevant 162-prime windows from their ranks gives:

- At prime count 5,418,139, the cone starts at 93,685,321 and ends at 93,688,193. At depth 159 its three heights are **(0,2,10)**, then (2,8), then 6. Thus the old cap-four handoff fails. Changing that right height from 10 to 6 in a model would preserve its residue mod 4 and change the apex to 2.
- At prime count 5,418,143, the cone starts at 93,685,357 and ends at 93,688,303. At depth 155 its heights divided by two are **(4,0,10,1,10,0,0)**. For the same shape (4,0,u,1,v,0,0) with u,v∈{8,10,12}, put w=||u−v|−1|. Four folds give (|u−5−w|,0,|v−1−w|). Since u−5≥w and v−1≥w, the divided depth-161 height is **|u−v−4|** (the shared middle loss w cancels). Thus u=v=10 gives raw height 8, the first cap-six break. Replacing (u,v) by (10,8) or (12,10) in the model makes raw height 4, without changing either parity. In this two-unknown model both individual coordinate reads are necessary to recognize the actual bad case, but one signed magnitude difference suffices. The alternatives are not claimed to be prime-realized.

The cap failure has a concrete signed-magnitude cause, not a shortage of parity reads. The needed joint difference is analogous to the [named two-arm comparison](https://github.com/eliottcassidy2000/translations/commit/51f794cdc23a4ec96c5fa6c265db694c60ed6db1) rather than to independently preserving both summaries, and the [hot-spike shadow example](https://github.com/eliottcassidy2000/math/blob/363dca221f4fc74999482292c192df3bd3b73516/research/gilbreath_hot_gap_pascal_shadow_exact_stabilization_threshold.md) is a different warning against carrying only a Pascal carrier. The [first million-prime case](https://github.com/eliottcassidy2000/each-problem/blob/e191a1e7eef56032a68ebe0fbff791156b892a36/gilbreath/cap-six-wall-million-prime-prefix-four-witnesses.md) is reproduced. No proof of bounded cap-entry time or the infinite wall is claimed.

## Replays (JavaScript, large sieve)

```js
console.log((()=>{
const C=[1_000_000,2_000_000,4_000_000],N=C.at(-1),limit=75_000_000,sieve=new Uint8Array((limit+1)>>1);
for(let p=3;p*p<=limit;p+=2)if(!sieve[p>>1])for(let j=p*p;j<=limit;j+=2*p)sieve[j>>1]=1;
const A=new Int32Array(N);let n=1;A[0]=2;for(let p=3;n<N&&p<=limit;p+=2)if(!sieve[p>>1])A[n++]=p;if(n<N)throw Error("sieve");
const ans=C.map(n=>({n,end:A[n-1],eight:null}));
function transform(B){for(let b=1;b<B.length;b*=2)for(let j=0;j<B.length;j+=2*b)for(let k=0;k<b;k++)B[j+b+k]^=B[j+k];}
const Q=new Uint8Array(2**Math.ceil(Math.log2(N-1)));for(let i=0;i<N-1;i++)Q[i]=((A[i+1]-1)/2)&1;transform(Q);
let maxZero=0,startOfMax=null,cur=0;
for(let i=0;i<N-1;i++){if(Q[i])cur=0;else if(++cur>maxZero){maxZero=cur;startOfMax=i-cur+1;}}
function drop(R,depth){
 const n=R.length-1,a=new Uint8Array(n);for(let j=0;j<n;j++){if(R[j+1]&1)throw Error("even");a[j]=R[j+1]>>1;}

 let p=0,s=0;
 while(p<n){if(a[p]!==0&&a[p]!==4){p++;continue;}let j=p;while(j<n&&(a[j]===0||a[j]===4))j++;
   if(j-p>s){let T=new Uint8Array(2**Math.ceil(Math.log2(j-p)));for(let u=p;u<j;u++)T[u-p]=a[u]>>2;transform(T);
   for(let u=j-p-1;u>=s;u--)if(T[u]){s=u+1;break;}}
   p=j;
 }
 let sub=(i,d)=>{let b=Array.from(a.subarray(i,i+d+1));for(let t=d;t>0;t--)for(let j=0;j<t;j++)b[j]=Math.abs(b[j+1]-b[j]);return b[0];};
 for(let t=0;t<s;t++)if(sub(0,t)>1)throw Error("handoff wall");
 const m=n-s,odds=[];for(let j=0;j<m;j++)if(Q[depth+s+j])odds.push(j);
 const cache=new Map(),keys=[],initial=odds[0]??m,counts=[0,0];
 function read(i){if(!cache.has(i))cache.set(i,sub(i,s));return cache.get(i);}
 for(let j=0;j<initial;j++)if(read(j)>1)throw Error("initial");
 let longest=0,last=-1;
 for(let k=0;k<odds.length;k++){let j=odds[k],L=(odds[k+1]??m)-j;
   for(let i=longest;i<L;i++){counts[0]++;if(last>=i)continue;
     let t=i+j;while(t>=i){let u=read(t);if(u===1||u===2)break;t--;}
     if(t<i)throw Error("no separator");keys.push([t,read(t)]);last=t;
   }
   longest=Math.max(longest,L);
 }
 return {s,initial,keys,intervals:counts[0],localSites:cache.size,offwallTotal:m,differenceWork:cache.size*s*(s+1)/2+s*(s-1)*(s+1)/6};
}
let d=0;
while(ans.some(x=>x.eight===null)){
 if(d&&A[0]!==1)throw Error("early wall");let l=0,m=0;
 for(let i=0;i<C.length;i++){let e=C[i]-d;for(;l<e;l++)if(A[l]>m)m=A[l];if(m<=8&&ans[i].eight===null){ans[i].eight=d;ans[i].certificate=drop(A.subarray(0,e),d);}}
 if(ans.every(x=>x.eight!==null))break;
 for(let i=0;i+1<N-d;i++){const v=A[i+1]-A[i];A[i]=v<0?-v:v;}d++;
}
return {ans,maxZero,startOfMax};
})());
console.log((()=>{
const C=[5_418_139,5_418_143],limit=105_000_000,S=new Uint8Array((limit+1)>>1);
for(let p=3;p*p<=limit;p+=2)if(!S[p>>1])for(let j=p*p;j<=limit;j+=2*p)S[j>>1]=1;
const bins=C.map(n=>[]);let r=1;
for(let p=3;r<C.at(-1)&&p<=limit;p+=2)if(!S[p>>1]){r++;for(let j=0;j<C.length;j++)if(r>=C[j]-161&&r<=C[j])bins[j].push(p);}
return bins.map((P,i)=>{let a=P,levels={};for(let d=0;d<=161;d++){if(d>=155)levels[d]=a;if(d<161)a=a.slice(1).map((v,j)=>Math.abs(v-a[j]));}
let early={};for(let c of [6,8,10,12,14,16,20,32,64]){let n=P.length-1,b=P.slice(1).map((x,j)=>x-P[j]);for(let j=1;j<162;j++){let m=Math.max(...b);if(m<=c){early[c]=j;break;}b=b.slice(1).map((x,j)=>Math.abs(x-b[j]));}}
return {r:C[i],start:P[0],end:P.at(-1),levels,early};});
})());
```

## Exact single-gap sensitivity on both breaking cones

Following [Hardy's shared-gap identification](https://github.com/eliottcassidy2000/math/blob/7cf6edc130f22916372da286f76cdc5c93357744/research/gilbreath_depth161_first_cap_breaks_share_one_gap_20261215.md), replace only the common raw gap 180 between 93,685,439 and 93,685,619 by an even model variable M, keeping every other raw gap fixed. This is a tape perturbation, not a claim that the resulting tape is prime. The exact simultaneous result is:
```
both depth-161 heights are ≤6  iff  0≤M≤170, for even M.
```
This joint threshold holds **despite** the individual heights being nonmonotone. For example the actual pair at 180 is (6,8), lowering to 178 gives (6,12), 172 gives (2,8), and 170 gives (2,4). The first cone alone comes back down to 6 at 194, but the second is then 16.

To certify all large M without extrapolating a finite scan, use the [hot-gap Pascal shadow theorem](https://github.com/eliottcassidy2000/math/blob/363dca221f4fc74999482292c192df3bd3b73516/research/gilbreath_hot_gap_pascal_shadow_exact_stabilization_threshold.md). The gap lies at offsets 8 and 4 in the respective gap lists, neither a submask of 161. Hence the final heights are independent of M in the stabilized range. The exact simultaneous-array thresholds from the integer shadow are T=366 and T=242; the respective stable apex heights are 102 and 40. Dense replay over the finitely many nonnegative even M below 366 therefore completes the certification (the code also verifies through 512). This is a concrete shared-source diagnostic: the common gap can be sufficient to price both blockers in this **fixed background**, though its magnitude does not monotonically price either blocker separately.

## Six-million checkpoint

At 6,000,000 primes, endpoint 104,395,301, the first cap-eight row occurs at depth 169. Its top-height runs drop by two folds; the actual cap at depth 171 is six, not four. After the early wall check and parity, the late certificate reads one initial zero and separators at off-wall indices 1, 3, and 33. The seven-read four-million certificate does not carry forward as a certificate for this new handoff; the depth and required intervals changed. Computing the four actual heights and the two interstitial wall steps uses 13 local integer differences from the cap-eight row. The cap-six row does not have to be materialized.

Additional replays:

```js
console.log((()=>{
const C=[5_418_139,5_418_143],limit=105_000_000,S=new Uint8Array((limit+1)>>1);
for(let p=3;p*p<=limit;p+=2)if(!S[p>>1])for(let j=p*p;j<=limit;j+=2*p)S[j>>1]=1;
const bins=C.map(n=>[]);let r=1;
for(let p=3;r<C.at(-1)&&p<=limit;p+=2)if(!S[p>>1]){r++;for(let j=0;j<C.length;j++)if(r>=C[j]-161&&r<=C[j])bins[j].push(p);}
const C0=bins.map(P=>{let idx=P.indexOf(93685439);if(idx<0||P[idx+1]!==93685619)throw Error("gap");return {idx,A:P.slice(1).map((p,j)=>p-P[j])};});
function A(M,j){let {idx,A:a}=C0[j];let b=a.slice();b[idx]=M;for(let d=b.length-1;d>0;d--)for(let i=0;i<d;i++)b[i]=Math.abs(b[i]-b[i+1]);return b[0];}
const exact=[],safe=[];
for(let M=0;M<=512;M+=2){let a=A(M,0),b=A(M,1);if(a<=6&&b<=6)safe.push(M);if(M>=160&&M<=210)exact.push([M,a,b]);}
function shadow(W){let a=W.A.slice(),B=a.map((x,j)=>+(j===W.idx));a[W.idx]=0;let T=0;
 while(a.length>1){let R=[],P=[];for(let i=0;i+1<a.length;i++){let p=B[i]^B[i+1], r=p?a[i]+a[i+1]:Math.abs(a[i]-a[i+1]);R.push(r);P.push(p);if(p)T=Math.max(T,r);}a=R;B=P;}
 return {T,tail:a[0],hasM:B[0]};}
return {idx:C0.map(a=>a.idx),safe,exact,shadow:C0.map(shadow)};
})());
console.log((()=>{
const C=[6_000_000],N=C.at(-1),limit=110_000_000,sieve=new Uint8Array((limit+1)>>1);
for(let p=3;p*p<=limit;p+=2)if(!sieve[p>>1])for(let j=p*p;j<=limit;j+=2*p)sieve[j>>1]=1;
const A=new Int32Array(N);let n=1;A[0]=2;for(let p=3;n<N&&p<=limit;p+=2)if(!sieve[p>>1])A[n++]=p;if(n<N)throw Error("sieve");
const ans=C.map(n=>({n,end:A[n-1],eight:null}));
function drop(R){
 const n=R.length-1,a=new Uint8Array(n);for(let j=0;j<n;j++){if(R[j+1]&1)throw Error("even");a[j]=R[j+1]>>1;}
 function transform(B){for(let b=1;b<B.length;b*=2)for(let j=0;j<B.length;j+=2*b)for(let k=0;k<b;k++)B[j+b+k]^=B[j+k];}
 let p=0,s=0;
 while(p<n){if(a[p]!==0&&a[p]!==4){p++;continue;}let j=p;while(j<n&&(a[j]===0||a[j]===4))j++;
   if(j-p>s){let T=new Uint8Array(2**Math.ceil(Math.log2(j-p)));for(let u=p;u<j;u++)T[u-p]=a[u]>>2;transform(T);
   for(let u=j-p-1;u>=s;u--)if(T[u]){s=u+1;break;}}
   p=j;
 }
 let cap=0; if(s===2){let v0=Math.abs(a[0]-a[1]);for(let j=0;j+2<n;j++){const v1=Math.abs(a[j+1]-a[j+2]);cap=Math.max(cap,Math.abs(v0-v1));v0=v1;}}
 let sub=(i,d)=>{let b=Array.from(a.subarray(i,i+d+1));for(let t=d;t>0;t--)for(let j=0;j<t;j++)b[j]=Math.abs(b[j+1]-b[j]);return b[0];};
 for(let t=0;t<s;t++)if(sub(0,t)>1)throw Error("handoff wall");
 const Q=new Uint8Array(2**Math.ceil(Math.log2(n)));for(let j=0;j<n;j++)Q[j]=a[j]&1;transform(Q);
 const m=n-s,odds=[];for(let j=0;j<m;j++)if(Q[s+j])odds.push(j);
 const cache=new Map(),keys=[],initial=odds[0]??m,counts=[0,0];
 function read(i){if(!cache.has(i))cache.set(i,sub(i,s));return cache.get(i);}
 for(let j=0;j<initial;j++)if(read(j)>1)throw Error("initial");
 let longest=0,last=-1;
 for(let k=0;k<odds.length;k++){let j=odds[k],L=(odds[k+1]??m)-j;
   for(let i=longest;i<L;i++){counts[0]++;if(last>=i)continue;
     let t=i+j;while(t>=i){let u=read(t);if(u===1||u===2)break;t--;}
     if(t<i)throw Error("no separator");keys.push([t,read(t)]);last=t;
   }
   longest=Math.max(longest,L);
 }
 return {s,actualCapAtHandoff:s===2?Math.max(1,2*cap):null,capFourSuffices:s===2&&cap<=2,initial,keys,intervals:counts[0],localSites:cache.size,offwallTotal:m,differenceWork:cache.size*s*(s+1)/2+s*(s-1)*(s+1)/6};
}
let d=0;
while(ans.some(x=>x.eight===null)){
 if(d&&A[0]!==1)throw Error("early wall");let l=0,m=0;
 for(let i=0;i<C.length;i++){let e=C[i]-d;for(;l<e;l++)if(A[l]>m)m=A[l];if(m<=8&&ans[i].eight===null){ans[i].eight=d;ans[i].certificate=drop(A.subarray(0,e));}}
 if(ans.every(x=>x.eight!==null))break;
 for(let i=0;i+1<N-d;i++){const v=A[i+1]-A[i];A[i]=v<0?-v:v;}d++;
}
return ans;
})());
```
