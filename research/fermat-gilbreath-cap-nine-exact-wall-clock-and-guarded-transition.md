# A binary interior can still flip the Gilbreath wall: exact cap-nine transfer

The [cap-nine cooling result](https://github.com/eliottcassidy2000/math/blob/bb2bff3548cfe7366e2e58eddcea933a21022041/research/fermat-gilbreath-cap-nine-exact-binary-cooling-depth-sixty.md) says that after 60 differences, an actual consecutive-prime gap segment using only {2,6,10,14,18} has entries 0 or 4. Here is the exact wall transfer for that strip, and an explicit small-prime fence certifying that its last-hot/first-cold transition is sharp on consecutive primes **conditional on Dickson's prime-tuples conjecture**. The odd boundary variable here is marked separately; this does not construct a counterexample starting at prime 2.

Let g_i be the even gap tape, b_i=1 for g_i=6 or 14 and b_i=0 otherwise, and w_t an odd boundary immediately to its left, at diff depth t from that tape. Its recurrence is w_(t+1)=|w_t−Δ^t g_0| while the relevant inputs exist. At t≥60, put B_t=XOR_(j submask t) b_j. Then the only possible moves are identity (B_t=0) or z↦|z−4| (B_t=1). Write w_60=4u+r where r=1 or 3. After h active pulses, the exact height is 4(u−h)+r for h≤u; for h≥u, it alternates between r and 4−r with parity h−u. In particular if w_60=1, every later wall value is 1 or 3, and it is 3 at depth T exactly when the single finite **endpoint difference of two Pascal rows** is odd:
```
  XOR_(t=60..T−1) B_t = [ ((1+S)^T + (1+S)^60)/S · b ]_0.
```
Here S is the shift and the numerator is divisible by S over F2, by the geometric-sum identity. Agreement of just the final footprint or total orange area does not supply this phase. In this cooled strip an interval with no active pulses is equivalent to the same-length initial prefix of (1+S)^60 b being zero: the vertical array of differences and the horizontal initial values are related by a unit triangular Pascal transform. In particular a zero-pulse interval starting at depth 60 with R≥5 pulses tested forces b_i=b_(i+64) for 0≤i<R−4, since (1+S)^64=1+S^64. The period condition is necessary, not sufficient.

## A small-prime guarded last-hot/first-cold witness

The normalized letters v=(g−2)/4 of the word are
```
4404142434243442324440202024024042443244140210201420420204243
```
They have span 710, with 62 marked endpoints. The left 60 gaps give normalized depth-59 apex 2 (raw 8), while the entire word gives normalized depth-60 apex 1 (raw 4). Thus even at the earliest uniformly cooled row the strip can send a 4 to an odd wall; a reset to boundary 1 then goes to 3, not 1.

The following **36 primes, none above 151**, suffice to guard every hole. This is an explicit construction, not an optimality claim. Each pair is (prime, forbidden offset residue).
```
[[2,1],[3,1],[5,4],[7,2],[11,4],[13,3],[17,10],[19,6],[23,14],[29,2],[31,3],[37,8],[41,20],[43,9],[47,22],[53,4],[59,12],[61,5],[67,59],[71,50],[73,3],[79,21],[83,20],[89,7],[97,35],[101,98],[103,14],[107,12],[109,1],[113,107],[127,21],[131,31],[137,99],[139,32],[149,57],[151,127]]
```
Choose the start a mod M by a≡−r mod p for each pair. The solution is
```
a=223751673102683483889568915803695933514744700018059959984321
M=225319534991831177328890236228992001350685163362356544091910
```
For sufficiently large nonnegative k, every unmarked integer in [a+Mk,a+Mk+710] is composite, and each marked integer is coprime to M. Every prime ≤151 is in M; any prime not dividing M is larger than the 62 marked linear forms, so the forms are admissible there as well. Dickson therefore gives infinitely many actual consecutive-prime copies, conditionally. The CRT coverage itself and the word's two difference values are unconditional. The construction adapts [the compact q=13 fence](https://github.com/eliottcassidy2000/math/blob/36b5961dc14b57bd5e91604136ff086187d749c7/research/lagrange-gilbreath-q13-guard-exact-largest-prime-89.md), keeping the consecutive-prime requirement literal rather than treating surviving prime marks as enough.

The boundary calculation applies only once the inlet is certified binary, and only for the specified odd-gap alphabet or another certified {0,4} strip. In an actual prime-2 proof one must control the arrival of those pulses at the same wall and handle other gap types. The result separates the maximum-height problem, which can be bounded by the staircase, from a remaining single-bit crossing problem.

## Independent replay

```js
function guard(word){
 const pp=[];for(let p=2;p<=1000;p++)if(pp.every(q=>p%q))pp.push(p);
 const A=[0];for(const x of word)A.push(A.at(-1)+2+4*Number(x));
 const end=A.at(-1),marks=new Set(A);
 let holes=[];for(let x=0;x<=end;x++)if(!marks.has(x))holes.push(x);
 const rows=[];
 for(const p of pp){
   if(!holes.length)break;
   const has=new Uint8Array(p);for(const x of A)has[x%p]=1;
   const count=new Uint16Array(p);for(const x of holes)if(!has[x%p])count[x%p]++;
   let r=0;for(let j=1;j<p;j++)if(count[j]>count[r])r=j;
   if(!count[r])continue;
   rows.push([p,r,count[r]]);holes=holes.filter(x=>x%p!==r);
 }
 if(holes.length)throw Error('uncovered');
 let M=1n,a=0n;
 for(const [p,r] of rows){
   let j=0n; const P=BigInt(p);while((a+M*j+BigInt(r))%P)j++;
   a+=M*j;M*=P;
 }
 for(let j=0;j<=end;j++){
   const allowed=rows.every(([p,r])=>j%p!==r);
   if(allowed!==marks.has(j))throw Error('CRT coverage');
 }
 return {count:rows.length,cap:rows.at(-1)[0],rows,span:end,M:M.toString(),a:a.toString()};
}
const w="4404142434243442324440202024024042443244140210201420420204243";
function apex(w){let a=[...w].map(Number);while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));return a[0];}
const q=guard(w);
if(apex(w.slice(0,60))!==2||apex(w)!==1||q.M!=="225319534991831177328890236228992001350685163362356544091910"||q.a!=="223751673102683483889568915803695933514744700018059959984321")throw Error("guard or apex");
let tests=0,seed=16891;
for(let trial=0;trial<512;trial++){
 const b=Array.from({length:120},()=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>29)&1);
 const sub=(t,j)=>(t&j)===j;
 const B=t=>b.reduce((z,x,j)=>sub(t,j)?z^x:z,0);
 const start=1+2*(trial%20),u=start>>2,r=start%4;let z=start,count=0,h=0;
 for(let T=61;T<=120;T++){
   const v=B(T-1);h+=v;count^=v;z=Math.abs(z-4*v);
   const s=b.reduce((s,x,j)=>(sub(T,j+1)!==sub(60,j+1))?s^x:s,0);
   const ans=h<=u?4*(u-h)+r:((h-u)&1)?4-r:r;
   if(s!==count||z!==ans)throw Error("boundary");
   tests++;
 }
}
console.log({tests,guard:q.count,span:q.span});
```
