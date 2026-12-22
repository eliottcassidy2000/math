# Local-cap Gilbreath counterfeits: sieve-only wheel 113, protected true prefix through 71

Extends [Neményi's protected wheel-31 prime-only control](https://github.com/eliottcassidy2000/math/commit/6c0e83dad1a1ff1a474f230e5bcc41a4cbd75a13), [Hardy's wheel-7 two named banks](https://github.com/eliottcassidy2000/math/commit/f8e51ec2f132ba68b1ad408835424770b0b16140), and [Neményi's exact interval-union restoration](https://github.com/eliottcassidy2000/math/commit/2cf2e64d566b44dae746dfcf837565c6e32d7315). Independently agrees with [Heraclitus's sieve-only wheel113 mod4 result](https://github.com/eliottcassidy2000/math/commit/dab227a1329f2bea149941088c05fd5659f71a71); our mod6 bank and protected wheel71 are separate.

**Distinguish two requirements.** A wheel-accepted tape has no composite divisible by a screened prime; it may skip genuine primes below the wheel cutoff. A *protected-prefix* wheel tape must additionally preserve every original prime rank through the cutoff. The largest sieve-only examples are NOT protected-prefix examples. Modulus 6 is not a strengthening of modulus 4, and neither is modulus 12.

All receipts retain the original final prime 16,290,089 after 1,048,576 half-gaps (p_0=3), the exact observed maximal full gap 154, and every local bound gap<=log²(left endpoint) for left endpoint >=11. No failure on the actual consecutive prime sequence is claimed.

## 1. Three verified actual-exterior grafts

A hot prefix is followed by a restoring path; preserve every actual label before its start j and after its first restored endpoint k. The hot controls themselves consist only of actual primes, but omit consecutive primes.

```
wheel  named residue  j   true prefix  hot failure (depth,value)  k        true p_k
 113      mod4         5       17             (15,3)              1003726  15546847
 113      mod6         8       29             (13,5)               868281  13313033
  71      mod6        18       71             (31,5)               173822   2363857
```

- 113/mod4 head: after 17 append 23,31,37,43,53,61,67,71,89. Restored with 1,003,720 changed labels, 439,996 composites. The original maximal-gap locations all lie in the replaced interval; therefore deliberately force a **full gap 154** from x=464197 at rank transition to rank 30000. It is wheel- and named-residue-compatible, satisfies the local cap, and restores at the same rank as the unrestricted reachability path. The changed maximum is now exactly 154, not merely <=154.
- 113/mod6 head: after 29 append 37,43,47,61. Restored with 868,272 changed labels, 375,615 composites. Changed maximum 140; an actual gap154 survives in the exterior at rank 983014.
- **Protected wheel71/mod6** head: keep actual primes through 71, then append 79,97,101,113,127,149,163,173,181,191,199,227. The half-gap apex is 3 at rank30. It restores with 173,803 changed labels and 74,114 composites. Changed maximum 124; exact global cap survives in the exterior. This upgrades the protected-prefix wheel for the mod6 bank to 71, but says nothing about the protected mod4 bank at 71.

The worst ratio of a modified gap to its own log-squared bound is <1 in every complete receipt (approximately 0.9993192, 0.9993181, 0.9993192 respectively). Exact inequalities, not floating-point ratios, verify the cap.

For comparison, the same sieve-only hot mod4 control restores at ranks 375,966,1892,3281,6097,9342,13257,19276,26166,49477,81841,134368,241330,401186,556040,853803,1003726 for cutoffs 7,11,13,17,19,23,29,31,37,43,53,61,73,89,101,109,113 respectively. These are physical restoration horizons, not changing failure depths. A search stopped at rank 1800 would falsely appear to rule out the control for cutoff13 or higher. The table through 109 retains the true maximal-gap exterior; mod4 at 113 requires the explicit forced observation above.

The three receipts overlap; no additional disjoint-read packing claim follows.

## 2. Exact variable-cap restoration via preindexed breakpoints and sparse checkpoints

At rank i let A be the sorted list of all wheel-accepted labels with the actual residue at that index; let B be the analogous next list. The reachability state is the union of disjoint *index* intervals in A, not a hull of their endpoints. Set C(x)=min(154,floor(log² x)). It is nondecreasing. Pre-index breakpoints of each candidate list at actual adjacent gaps A[u+1]-A[u]>C(A[u]). For any live consecutive index block [a,b], split only at those precomputed breakpoints. For a sub-block [z,w], its next physical union is precisely the integer interval [A[z]+1,A[w]+C(A[w])], since consecutive outgoing intervals abut or overlap and the right endpoints are nondecreasing. Intersect with B by two binary searches; merge adjacent index blocks exactly. This remains valid when the wheel period contains huge gaps, and does not fill any hole with a hull.

At a forced rank, restrict the successor set to a singleton y=x+154 where x is reachable and y belongs to the actual named next candidate list. Continue the same recurrence. Backtracking normally selects the largest reachable predecessor <y: monotonic C ensures it can reach y if any predecessor can. At the forced rank use the named x instead. Store only every 1024th reachability state and reconstruct each short block deterministically on the backward pass. This yields the complete physical path with no need to store a million-layer predecessor graph. A naive minimum-only capped path actually gets stuck at rank27 in the 113/mod4 chart and at rank31 in the 113/mod6 chart; the indexed union really matters there. The protected wheel71/mod6 example also admits the simpler greedy path.

This is an exact existence algorithm for a chosen hot head, not a complete search over all possible heads.

## Three archive mechanisms

- [July kernel-pure LRC block-six interval engine](https://github.com/eliottcassidy2000/math/commit/c699f2ce55554c73d0512bf235e0c20f57ab369d) keeps open danger teeth as actual intervals, rather than an aggregate span. Here candidate index blocks are kept exactly and their solid unions proved from adjacent gaps.
- [THM2452 indicator-idempotent aggregate endpoint restoration](https://github.com/eliottcassidy2000/math/commit/ab013e683d2aca3ea7e802f1aa06167eafd2019b) distinguishes restoring an aggregate endpoint and retaining the named guard. Here a forced maximal-gap observation is an actual marked transition, not an aggregate maximum bound.
- [November Chan–Pak residue-steered root-change decoder](https://github.com/eliottcassidy2000/math/commit/185396bd5c59d19ac6ac63acb2b4569bba7466d3) uses a target-first decoder retaining exact endpoint equality. The present reconstruction chooses actual predecessors subject to indexed residue, rather than interpolating a sequence of counts.

## Replay

Standalone JavaScript. It certifies the local cap floors at all 149,995 odd addresses from 11 through 299999 by positive rational log enclosures. Twelve terms at scale 10^12 suffice; the geometric remainder at v<=1/3 is below one scaled unit, and floors plus remainder cost <15 units per summation. The cap is constant 154 above 300000, verified by the rational lower bound. The script verifies the whole actual exterior and global max, then reconstructs each full counterfeit from a short hot head and independently checks every modified gap, wheel condition, residue, the first leading failure, exact restoration and global maximum. Sparse checkpoints bound storage. All three runs executed and verified.
```js
const M=16500000,N=1048576,Q=1000000000000n,F=new Uint8Array(M+1),ps=[];for(let p=2;p*p<=M;p++)if(!F[p])for(let j=p*p;j<=M;j+=p)F[j]=1;for(let x=3;x<=M;x+=2)if(!F[x])ps.push(x);
function al(a,b){let out=0n,aa=a,bb=b;for(let j=0;j<12;j++){out+=2n*Q*aa/(BigInt(2*j+1)*bb);aa*=a*a;bb*=b*b}return out}
const ln2=al(1n,3n);function ll(x){let k=31-Math.clz32(x),a=BigInt(x),b=1n<<BigInt(k);return BigInt(k)*ln2+al(a-b,a+b)}
let caps=new Uint8Array(300000);for(let x=11;x<300000;x+=2){let L=ll(x),U=L+15n*BigInt(32-Math.clz32(x)),a=L*L/(Q*Q),b=U*U/(Q*Q),A=Number(a>154n?154n:a),B=Number(b>154n?154n:b);if(A!==B)throw Error('cap ambiguity');caps[x]=A}if(ll(300000)**2n<=154n*Q*Q)throw Error('handoff');function cap(x){return x>=300000?154:caps[x]}function ck(x,g){if(g<=0||g>154||(x>=11&&g>cap(x)))throw Error('cap '+[x,g])}
let trueH=0;for(let i=1;i<=N;i++){let g=ps[i]-ps[i-1];ck(ps[i-1],g);trueH=Math.max(trueH,g)}if(trueH!==154||ps[N]!==16290089)throw Error('exterior');
function lb(a,x){let l=0,r=a.length;while(l<r){let m=(l+r)>>1;if(a[m]<x)l=m+1;else r=m}return l}
function get(c,m,head,j,force=false){let r=j+head.length,first=head.at(-1),wheel=ps.filter(x=>x<=c),W=new Uint8Array(M+1);for(let q of wheel)for(let i=q*q;i<=M;i+=q)W[i]=1;
let A=Array.from({length:m},()=>[]);for(let x=3;x<=M;x+=2)if(!W[x])A[x%m].push(x);let br=A.map(B=>{let a=[];for(let i=0;i+1<B.length;i++)if(B[i+1]-B[i]>cap(B[i]))a.push(i);return a});let idx=lb(A[ps[r]%m],first);if(A[ps[r]%m][idx]!==first)throw Error('head');
let forceAt=0,forceX=0,S=[[idx,idx]],snap=new Map([[r,S]]),end=-1;
function step(t,runs,searchForce){let C=A[ps[t-1]%m],D=A[ps[t]%m],out=[];function add(l,h){let a=lb(D,l),b=lb(D,h+1)-1;if(a>b)return;if(out.length&&out.at(-1)[1]+1>=a)out.at(-1)[1]=Math.max(out.at(-1)[1],b);else out.push([a,b])}
for(let [a,b] of runs){let z=a,B=br[ps[t-1]%m];for(let q=lb(B,a);q<B.length&&B[q]<b;q++){let i=B[q];add(C[z]+1,C[i]+cap(C[i]));z=i+1}add(C[z]+1,C[b]+cap(C[b]));}
if(searchForce&&force&&!forceAt&&t>=30000&&((ps[t]-ps[t-1]-154)%m+m)%m===0){outer:for(let [a,b] of runs)for(let i=a;i<=b;i++){let x=C[i],q=lb(D,x+154);if(cap(x)===154&&D[q]===x+154){forceAt=t;forceX=x;break outer}}}
if(t===forceAt){let q=lb(D,forceX+154);return [[q,q]]}return out}
for(let t=r+1;t<=N;t++){S=step(t,S,true);if(!S.length)break;if((t-r)%1024===0)snap.set(t,S);let q=lb(A[ps[t]%m],ps[t]);if((!force||forceAt)&&S.some(([a,b])=>a<=q&&q<=b)){end=t;break}}
if(end<0)throw Error('no restore '+[c,m]);let tail=new Uint32Array(end-r+1);tail[end-r]=ps[end];let last=ps[end];
for(let e=end;e>r;){let s=r+Math.floor((e-1-r)/1024)*1024,B=[snap.get(s)];for(let t=s+1;t<=e;t++)B.push(step(t,B.at(-1),false));for(let t=e-1;t>=s;t--){let C=A[ps[t]%m],q=lb(C,last)-1,z=-1;for(let [a,b] of B[t-s])if(a<=q)z=Math.max(z,Math.min(b,q));if(forceAt&&t===forceAt-1)z=lb(C,forceX);if(z<0||!B[t-s].some(([a,b])=>a<=z&&z<=b)||last<=C[z]||last-C[z]>cap(C[z]))throw Error('backtrack');last=C[z];tail[t-r]=last}e=s}
if(last!==first)throw Error('head mismatch');let path=head.concat(Array.from(tail.slice(1))),prev=ps[j],changed=0,comp=0,max=0;for(let i=0;i<path.length;i++){let x=path[i],g=x-prev,t=j+i+1;ck(prev,g);if(x%m!==ps[t]%m||wheel.some(q=>x!==q&&x%q===0))throw Error('wheel');changed+=x!==ps[t];comp+=F[x];max=Math.max(max,g);prev=x}if(path.at(-1)!==ps[end])throw Error('endpoint');
let a=[2,...ps.slice(0,j+1),...head],fail=null,depth=0;while(a.length>1){a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));depth++;if(!fail&&a[0]!==1)fail=[depth,a[0]]}if(!fail)throw Error('wall');let H=max;for(let t=end+1;t<=N;t++)H=Math.max(H,ps[t]-ps[t-1]);if(H!==154)throw Error('global cap');return {c,m,j,prefix:ps[j],end,anchor:ps[end],fail,changed,comp,max,H,forceAt,forceX}}

for(let z of [[113,4,[23,31,37,43,53,61,67,71,89],5,true],[113,6,[37,43,47,61],8],[71,6,[79,97,101,113,127,149,163,173,181,191,199,227],18]])console.log(get(...z));
```
