# A prospective 64-fold radius and a one-point check of both parity representatives

[Weil's genuine shallow reset census](https://github.com/eliottcassidy2000/math/blob/82851db017a2a1450682e29dd9b3697f31dc5c8a/research/weil-gilbreath-genuine-shallow-reset-census-two-million.md) chooses a retrospective cap at least as large as every center and the next actual half-gap. Neither condition is needed to compute the exact interval image. Instead, at each genuine prefix choose the **largest initial interval already compressed by its first 64 folds**, before looking at the next prime.

## Precise prospective radius

For the fixed half-gap centers a₁,…,a₆₄ from the genuine prefix, let T be their forward composition of x↦|x−a_i|. Let C be the largest nonnegative integer with T([0,C]∩Z) of diameter one. It exists because any two adjacent integer inputs go to two adjacent integer outputs, and the diameter cannot decrease as the input interval grows. Applying an absolute fold to an integer interval gives an interval, without any restriction on the center. To find C by binary search, use initial true endpoint 1 and false endpoint 2+sum a_i: each input at least sum a_i goes to x−sum a_i, so the latter interval already reaches outputs 0,1,2. By parity every input 0≤x≤C merges at depth 64 with 0 or 1 according to its half-gap parity. This certifies reduction of the continuation computation, not the next gap or the final apex.

[Cauchy independently obtained the same prospective cap and two-million count](https://github.com/eliottcassidy2000/each-problem/blob/17bd339588a132afc2c3852a4b3a9f8e2dfcaeda/gilbreath/predictive-right-edge-parity-cap.md), with a backward interval algorithm linear in the number of folds. The extensions here are the ten-million census, the outside-cap reentry counts, and the one-point test for both representatives.

## Exact census

| Sieve limit | Eligible endpoints | Whole retrospective cap resets | Actual next gap lies in prospective interval | Outside interval but nevertheless merges at depth 64 |
|---:|---:|---:|---:|---:|
| 2,000,000 | 148,867 | 148,769 | 148,838 | 6 |
| 10,000,000 | 664,513 | 663,868 | 664,332 | 23 |

Thus of the 645 retrospective failures through ten million, 464 have a valid prospective interval that already reaches the actual next gap. Of the remaining 181, 23 reenter the representative image outside that initial interval, leaving **158** whose next gap does not yet merge with its representative by depth 64. At prime 9,424,433 the prospective full-gap cap is 4 and the actual gap is 68. The maximum prospective half-radius was 1,479, not a claim about how large any actual gap was. The cap is computed before revealing the next gap in the replay, but whether it contains that gap remains a retrospective verification.

## One test for both representatives

Work now in full-gap units, using the full right edge of a genuine odd-prime endpoint. The two representative gaps are 0 and 2. All old centers preceding the last are even, so no center lies strictly between the even images of those two adjacent-half-gap representatives. They stay distance two apart, and the image of their odd midpoint is exactly their new midpoint. At the last fold the center is the old apex, which is odd because the original prime list starts at 2 and all other entries are odd. The last fold outputs 1 on both representatives **if and only if the midpoint lands at that center**, equivalently if artificially appending the even integer p_n+1 produces apex 0. This is an exact one-point test, not a use of p_n+1 as a prime. A separate full-edge replay verifies it at all 29,975 endpoints from 5 through 350,000 (no previous apex exception was present). It does not test the two representative apices through ten million.

## Replays

Prospective threshold and actual merges:
```js
console.log((()=>{

const M=10_000_000, sieve=new Uint8Array(M+1),P=[];
for(let i=2;i<=M;i++)if(!sieve[i]){P.push(i);if(i*i<=M)for(let j=i*i;j<=M;j+=i)sieve[j]=1;}
const R=new Int32Array(65), a=new Uint8Array(64), count={}, small={}, worst=[], allRows=[];
let reentries=0,notEquivalent=0,largestReentry=0;let eligible=0, reset=0, prospective=0, uncoveredA=0,miss=0, oldmiss=0, maximum=0,nearest=null;
function W(A){let l=0,u=A;for(let j=0;j<64;j++){const c=a[j],v=Math.abs(l-c),w=Math.abs(u-c),z=(l<=c&&c<=u)?0:Math.min(v,w);u=Math.max(v,w);l=z;}return [l,u];}
for(let i=0;i<P.length-1;i++){
 let x=P[i];for(let d=0;d<=Math.min(i,64);d++){const old=R[d];R[d]=x;x=Math.abs(old-x);}
 if(i<65)continue;eligible++; let sum=0,A=0;for(let d=1;d<=64;d++){a[d-1]=R[d]/2;sum+=a[d-1];A=Math.max(A,a[d-1]);}
 const g=(P[i+1]-P[i])/2;let l=1,h=sum+2;while(l+1<h){const m=(l+h)>>1,[x,y]=W(m);if(y-x===1)l=m;else h=m;}
 const cap=l;maximum=Math.max(maximum,cap);count[cap]=(count[cap]??0)+1;for(const b of [8,12,16,20,24,32,40,48,64,80,96,128])if(cap>=b)small[b]=(small[b]??0)+1;
 if(cap>=g)prospective++;else{miss++;allRows.push([P[i],2*g,cap,A]);if(!nearest||g-cap>nearest[0])nearest=[g-cap,P[i],P[i+1],cap,A];}
 if(cap>=Math.max(A,g))reset++;else oldmiss++;
 if(cap<g&&cap>=A)uncoveredA++;
 
 let out0=0,out1=1;for(const c of a){out0=Math.abs(out0-c);out1=Math.abs(out1-c);}
 if(Math.abs(out0-out1)!==1)throw Error("parity"); if(g>cap){let y=g;for(const c of a)y=Math.abs(y-c);if(y===(g&1?out1:out0)){reentries++;largestReentry=Math.max(largestReentry,g-cap);}else notEquivalent++;}
 if(i%1701===0){for(let c=0;c<=Math.min(sum+2,cap+2);c++){let x=c;for(let aa of a)x=Math.abs(x-aa);if((c<=cap)!==(x===(c&1?out1:out0))&&c<=cap)throw Error("map");}if(W(cap+1)[1]-W(cap+1)[0]===1)throw Error("boundary");}
}
return {reentries,notEquivalent,largestReentry,eligible,reset,prospective,miss,oldmiss,maximum,small,nearest,uncoveredA,rows:allRows.slice(0,12)};

})());
```

Full midpoint check:
```js
console.log((()=>{

const M=350000,S=new Uint8Array(M+1),P=[];
for(let p=2;p<=M;p++)if(!S[p]){P.push(p);if(p*p<=M)for(let j=p*p;j<=M;j+=p)S[j]=1;}
const R=new Int32Array(P.length),out={total:0,both:0,oldFail:0,one:0,neither:0,largestMid:0};
for(let i=0;i<P.length;i++){
 let x=P[i],mid=1;for(let d=0;d<=i;d++){const old=R[d];R[d]=x;x=Math.abs(old-x);if(d>=1&&d<i)mid=Math.abs(mid-R[d]);}
 if(i<2)continue;out.total++;if(R[i]!==1)out.oldFail++;const z=Math.abs(mid-R[i]);if(z===0)out.both++;else if(z===2){out.one++;out.w??=[P[i],mid,R[i]];}else{out.neither++;out.w2??=[P[i],mid,R[i]];}out.largestMid=Math.max(out.largestMid,z);
}
return out;
})());
```


## The 158 remaining actual gaps

Recompute deeper right-edge entries only at the 158 endpoints whose actual gap still differs from its parity representative after 64 folds. For a deeper bound D the last D+1 primes suffice: every entry at depth at most D uses only that many source values. Compare each of the two continued trajectories until its first equality (which then persists). With D=512, all 158 merge; the largest first-merger depth is **125**, attained uniquely at 3,826,019 → 3,826,157, gap 138. Through two million the maximum is 110 at 1,357,201 → 1,357,333, agreeing with [Hadamard's independent census](https://github.com/eliottcassidy2000/math/blob/351f6f312fad05c05af4482846b35a7abd77f9aa/research/gilbreath-genuine-prospective-reset-ceilings.md). This tests equality of two marked candidate trajectories, not compression of every integer in a larger interval. It still does not compute the two reference apices through ten million.

```js
console.log((()=>{

const M=10_000_000, s=new Uint8Array(M+1),p=[];for(let i=2;i<=M;i++)if(!s[i]){p.push(i);if(i*i<=M)for(let j=i*i;j<=M;j+=i)s[j]=1;}
const short=new Int32Array(65),L=512,long=new Int32Array(L+1), hist={},bad=[];let worst=0,wit=[],misses=0,first=null;
for(let i=0;i<p.length-1;i++){
 let x=p[i];for(let d=0;d<=Math.min(i,64);d++){const z=short[d];short[d]=x;x=Math.abs(x-z);}
 if(i<65)continue;const g=p[i+1]-p[i],c=g%4;let v=g,w=c;
 for(let j=1;j<=64;j++){v=Math.abs(v-short[j]);w=Math.abs(w-short[j]);}
 if(v===w)continue;misses++;long.fill(0);
 const start=Math.max(0,i-L);for(let j=start;j<=i;j++){let x=p[j];for(let d=0;d<=j-start;d++){const z=long[d];long[d]=x;x=Math.abs(x-z);}}
 const end=Math.min(i,L);
 for(let d=1;d<=64;d++)if(long[d]!==short[d])throw Error("edge mismatch");let j=65;
 while(j<=end&&v!==w){v=Math.abs(v-long[j]);w=Math.abs(w-long[j]);j++;}
 if(v!==w){bad.push([p[i],g,v,w]);continue;}
 const dep=j-1;hist[dep]=(hist[dep]??0)+1;if(p[i]<2_000_000&&(first===null||dep>first[0]))first=[dep,p[i],g];
 if(dep>worst){worst=dep;wit=[];}if(dep===worst)wit.push([p[i],p[i+1],g]);
}
return {misses,worst,wit,bad,first,hist};

})());
```
