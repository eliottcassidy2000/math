# A finite gap cap and a mod-four sign certificate can be combined without losing the wall height

The [exact last-site chart alias](https://github.com/eliottcassidy2000/math/blob/30fb5c39bf988bdeb95730646f01a71952b089c9/research/gilbreath_exact_prefix_unbounded_prime_endpoint_same_lower_chart_20261214.md) leaves the immediate-next-prime step exposed. The [crossing-contraction ledger](https://github.com/eliottcassidy2000/math/blob/3741c177d87eba6a088d2a25aa646c2e428824b7/research/gilbreath_last_prime_minimal_displacement_contraction_20261214.md) prices one alternative endpoint. Replace the pair by an entire interval and calculate what a short-gap estimate would actually need to supply.

## Exact prefix-only diameter test

Fix the old consecutive-prime prefix; let d_t be its right-edge drivers and F(z) the resulting new apex after starting the proposed final gap at z. For any real cap B>=0, F([0,B]) is the interval obtained by maintaining only two endpoints l,h. At step d, reflect the interval if it lies on one side of d. On a straddle replace its endpoints by 0 and max(d−l,h−d). The exact decrease in width on that straddle is min(d−l,h−d), with no decrease on other steps. Thus this right-edge certificate costs one pass in the prefix cone's exact driver, no enumeration of sign tapes or possible gap integers.

Write R for the largest **even** cap B with final diameter <=2. This cap exists since F is affine of slope one beyond sum d_t, and because the image intervals are nested it is computable by binary search. Every even gap has odd apex (the final driver is odd, all earlier drivers are even). If B<=R, each of the two possible mod-four apex residues identifies at most one odd integer in F([0,B]). Therefore a valid upper bound on the *next gap* combines with one mod-four wall test to determine the exact wall height: if the interval contains 1 and the prime apex is 1 mod 4, it equals 1. If the final diameter is <=1 and the interval contains 1, no mod-four test is needed. A natural prefix-only known reference is F(0), which need not be assumed to equal one without checking.

This is stronger than saying that the final endpoint must be the next prime: it gives a concrete quantitative corridor for a bound on that step. It is weaker than claiming next-prime estimates already fit the corridor uniformly. It is independent of linearized frozen-sign probe rank.

## Exact evidence and boundary

For the real consecutive prime prefixes through depth 8192 (last prime 84053), cap the next gap by the **largest full gap already seen**, excluding the new gap. There were 13 strict record events, with new records 2,4,6,8,14,18,20,22,34,36,44,52,72. At all nonrecords the historical cap works for the diameter-two test; in fact that cap never fails the test even at records, where it does not necessarily cover the new gap. Using the actual new gap as cap, the test passes at all 8192 depths. At every record depth the whole interval of even inputs from zero through the new gap has a single possible odd output, since the real diameter there is exactly one.

Doubling the historical cap works at every checked depth except 13; it covers the actual new gap at all but the initial unseeded depth 1. Thus a historical-cap height argument and a record-gap argument can be tested separately rather than asking unrelated residue choices to settle both. At depth 13 the failed doubled-cap diameter is a finite boundary of this stronger test, not a Gilbreath failure. At depth 4095, scanning the radii for all earlier prefixes found that after depth 100 the smallest observed R was 100. None of these checks proves growth of R, or domination of prime-gap records at unbounded scales.

```js
function diam(D,B,last=D.length){let l=0,h=B;for(let i=0;i<last;i++){const d=D[i];if(l<=d&&d<=h){h=Math.max(d-l,h-d);l=0;}else if(d>h){const x=d-h;h=d-l;l=x;}else{l-=d;h-=d;}}return h-l;}
function coverage(N){
 let c=new Uint8Array(300000),p=[];for(let n=2;n<c.length&&p.length<N+2;n++)if(!c[n]){p.push(n);for(let j=n*n;j<c.length;j+=n)c[j]=1;}
 let D=[1];let passed=0,minRatio=Infinity, mins=[],failure=[], minC=Infinity;
 for(let n=1;n<=N;n++){
 const g=p[n+1]-p[n];
 let lo=0,hi=2*(g+1);
 while(diam(D,hi)<=2)hi*=2;
 while(hi-lo>2){let m=2*Math.floor((lo+hi)/4);if(diam(D,m)<=2)lo=m;else hi=m;}
 if(lo>=g)passed++;else if(failure.length<40)failure.push([n,g,lo,p[n]]);
 if(lo/g<minRatio){minRatio=lo/g;mins.push([n,g,lo,p[n]]);}if(n>100)minC=Math.min(lo,minC);
 let a=[g];for(const d of D)a.push(Math.abs(a.at(-1)-d));D=a;
 }
 return {N,passed,minRatio,mins,failure,minC,last:p.at(-1)};
}
function recordTest(N){
 let c=new Uint8Array(300000),p=[];for(let n=2;n<c.length&&p.length<N+2;n++)if(!c[n]){p.push(n);for(let j=n*n;j<c.length;j+=n)c[j]=1;}
 let D=[1], record=0, badhist=[],bad2=[], badg=[], near=[],hist=0,rec=0;
 for(let n=1;n<=N;n++){
 const g=p[n+1]-p[n];if(g>record){rec++;if(rec<=20)near.push([n,p[n],g,record,diam(D,g)]);}
 if(diam(D,g)>2)badg.push(n);
 if(diam(D,record)>2)badhist.push(n);
 if(diam(D,2*record)>2)bad2.push(n);
 record=Math.max(g,record);
 let a=[g];for(const d of D)a.push(Math.abs(a.at(-1)-d));D=a;
 }return {N,p:p.at(-1),record,rec,near,badg,badhist,bad2};
}
const a=recordTest(8192);
if(a.p!==84053 || a.rec!==13 || a.badg.length || a.badhist.length || a.bad2.join()!=="13")throw Error("coverage");
const b=coverage(4095);
if(b.minC!==100 || b.passed!==4095)throw Error("radii");
```
