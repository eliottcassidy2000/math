# A new actual consecutive-prime accepted crown corner in the fixed phase

The previously missing accepted tape **3263615436** occurs on consecutive primes at
```
x = 308138266721941
x ≡ 271 (mod 2310),     j=133393189057.
```
This is the *same named phase* as the original crown, not a wider-phase substitute or pointwise near-match. The fourth difference row is 111111 and the literal z label is 2. Its exact prime list is
```
308138266721941
308138266721947
308138266721951
308138266721963
308138266721969
308138266721981
308138266721983
308138266721993
308138266722001
308138266722007
308138266722019
```
The only other wheel-allowed offsets are 12,18,36,46,76, and these are composite with respectively divisors 17,23,19,13,29. All remaining even offsets in [0,78] are ruled out by 3,5,7 or 11; odd offsets yield even integers. Thus exact primality of the eleven endpoints proves genuine consecutive adjacency, including both ends. Every retained site was checked by trial division against all primes through 17,553,867 (the square root cutoff). This is a finite actual-prime witness, not a conditional Dickson statement.

## The guard-class search

Extend the [original named-phase scan to 5.775 trillion](https://github.com/eliottcassidy2000/math/blob/dac9fc13bfd611d7f7d5719e3c02023b8999b6be/research/shannon-gilbreath-original-crown-primes-5p775-trillion.md) using [the complete five-guard menu](https://github.com/eliottcassidy2000/math/blob/551d3b86018ef2b0260d7900c87036efd404269f/research/euler-gilbreath-224-tuple-all-five-guard-menus.md). Rather than scan all roots, choose the missing tape and enumerate the 13·17·19·23·29 wheel on j. There are exactly 102,960 residue classes keeping every required prime site coprime to these five primes, and **264** that additionally give each hole an explicit divisor. The witness is in class 2,678,466 modulo 2,800,733. Filter required forms by further primes through 199, then through 1030, then base-two compositeness; exact division certifies any surviving entire tuple.

Within the five-guard class, starting at j=2,500,000,000, scan reached j=133393189057; 85,137 candidates survived primes through 197, 4,617 survived the next prime bank, and 7,541 individual base-two tests were performed up to and including the hit. No claim is made of smallest root outside this targeted guard class, or about every prior index. This is a new fixed-phase original accepted edge, and can be used with the other actual accepted edges in the team's Smith-board investigation.

The use of five guards is important: the original nine's actual-adjacency failures came from extra primes at omitted offsets; this search relegates that entire condition to exact congruences before testing any retained site. It merges the Rule90 parity, named hexagon integral read and the earlier CRT wheel/Ferrers boundary idea directly on consecutive primes.

## Replay

```js
const word="3263615436",sites=[0,6,10,22,28,40,42,52,60,66,78],holes=[12,18,36,46,76],P=[13,17,19,23,29],mod=2800733;
const B=271,M=2310,root=308138266721941;
const masks=P.map(p=>Array.from({length:p},(_,j)=>sites.some(o=>(B+M*j+o)%p===0)?-1:holes.reduce((s,o,k)=>s|(((B+M*j+o)%p===0)?1<<k:0),0)));
let cls=[],any=0;
for(let j=0;j<mod;j++){let m=0,ok=true;for(let i=0;i<P.length;i++){let a=masks[i][j%P[i]];if(a<0){ok=false;break}m|=a;}if(ok){any++;if(m===31)cls.push(j)}}
if(any!==102960||cls.length!==264)throw Error("guard count");
if(!cls.includes(((root-B)/M)%mod))throw Error("root guard");
for(const o of holes)if(!P.some(p=>(root+o)%p===0))throw Error("hole");
let cap=Math.floor(Math.sqrt(root+78)),s=new Uint8Array(cap+1);
for(let p=2;p<=cap;p++)if(!s[p]){
 if(sites.some(o=>(root+o)%p===0))throw Error("not prime");
 if(p*p<=cap)for(let z=p*p;z<=cap;z+=p)s[z]=1;
}
let row=[...word].map(Number);for(let i=0;i<4;i++)row=row.slice(1).map((x,j)=>Math.abs(x-row[j]));
if(row.join("")!=="111111")throw Error("row");
```
The full search loop is
```js
function scanGuarded(target,lo,hi){const {sites,holes,mod,cls}=target,B=271,M=2310;function isPrime(n){for(let k=2;k*k<=n;k++)if(n%k===0)return false;return n>1}let P=Array.from({length:1000},(_,j)=>31+j).filter(isPrime),mask=P.map(p=>{let a=new Uint8Array(p);for(let j=0;j<p;j++)a[j]=sites.every(o=>(B+M*j+o)%p!==0)?1:0;return a}),cut=P.findIndex(p=>p>197),smallMasks=mask.slice(0,cut),smallP=P.slice(0,cut),C=cls.map(j=>smallP.map(p=>j%p));let cand=0,mrCount=0,hits=[],passes=0;
function mr(n){let N=BigInt(n),d=N-1n,r=0;while(!(d&1n)){d>>=1n;r++}let x=1n,b=2n;for(let k=d;k;k>>=1n){if(k&1n)x=x*b%N;b=b*b%N}if(x===1n||x===N-1n)return true;for(let j=1;j<r;j++){x=x*x%N;if(x===N-1n)return true}return false}
function verify(root){let cap=Math.floor(Math.sqrt(root+78)),s=new Uint8Array(cap+1);for(let p=2;p<=cap;p++)if(!s[p]){if(sites.some(o=>(root+o)%p===0&&root+o!==p))return false;if(p*p<=cap)for(let q=p*p;q<=cap;q+=p)s[q]=1}return true}
let first=Math.floor(lo/mod),last=Math.floor((hi-1)/mod),R=smallP.map(p=>first*mod%p),inc=smallP.map(p=>mod%p);
for(let b=first;b<=last;b++){let base=b*mod;for(let i=0;i<cls.length;i++){let j=base+cls[i];if(j<lo||j>=hi)continue;let ok=true;for(let k=0;k<smallP.length;k++){let q=R[k]+C[i][k],p=smallP[k];if(q>=p)q-=p;if(!smallMasks[k][q]){ok=false;break}}if(!ok)continue;cand++;for(let k=cut;k<P.length;k++)if(!mask[k][j%P[k]]){ok=false;break}if(!ok)continue;passes++;let root=B+M*j;for(let o of sites){mrCount++;if(!mr(root+o)){ok=false;break}}if(ok&&verify(root)){hits.push({root,j});return {lo,hi,through:j+1,cand,passes,mrCount,hits}}}for(let k=0;k<R.length;k++){R[k]+=inc[k];if(R[k]>=smallP[k])R[k]-=smallP[k]}if((b-first)%50000===0&&b>first)notify({through:base,cand,passes,mrCount,hits});}return {lo,hi,through:hi,cand,passes,mrCount,hits}}
```
