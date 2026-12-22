# Gilbreath 467-wheel: complete three singleton guards and exact local prefix factors

2026-12-22. Extend [Erdős's scenario-mask transducer at cutoff 503](https://github.com/eliottcassidy2000/math/blob/566d8865c5b3141087e12f744d73d70949bb1d83/research/erdos-gilbreath-parallel-single-guard-521-wheel-and-five-equivalent-guards.md) and Hadamard's [pin-versus-two-deletions test at 499](https://github.com/eliottcassidy2000/math/blob/17dc93e36fee9efd6c66bec6a66b35a996c6d756/research/hadamard-gilbreath-509-single-guard-499-pinned-rank.md). This proves the full finite singleton family at lower prime wheel cutoffs, not the infinite conjecture.

Same bit tape, N=2^20 fixed endpoint 16290089, K=74999 half-gaps, depth 120 as those proofs. In one transducer pass retain a separate scenario bit for each of the four surviving 503 deletions. The other five candidates were already impossible at 503, and by chart inclusion cannot become safe at any smaller cutoff. The fixed original actual-prime graft proves no singleton outside those nine candidate addresses can succeed.

| cut | transitions | peak states | duplicate merges | safe singleton addresses |
|---:|---:|---:|---:|:---|
|499|2093171|19184|334332|779321,779381,779497,779689|
|491|2232937|19184|359110|same four|
|487|2975682|37650|506879|same four|
|479|3337473|37650|579295|same four|
|467|4476150|66388|810828|779381,779497,779689|

At 467 the first guard 779321 fails at rank 62496 with apex 2. Thus its cutoff 479 is sharp (there is no intermediate prime). The other three guards certify the entire binary depth-120 seed and hence the same finite conditional diagonal transport through rank 292391. In particular one guard remains sufficient and necessary at 467. This is a *full classification*, not merely a witness for one of the good choices. The 479 singleton result independently found by Neményi agrees. No claim that 467 is sharp for the other three.

## Exact named-prefix comparison: the square pays half as much

The following counts are of complete compatible prefixes, NOT of merged right-diagonal states.
- Deleting 779381 or 779497: 10,594 flexible positions, first 20,383. The two prefix counts are exactly equal, with 2,157 decimal digits and leading 14894548283449502117.
- Deleting 779689=883^2: 10,593 flexible positions, first 20,383. The total count is exactly twice either of the others, with 2,157 digits and leading 29789096566899004234.

The equality and factor two follow from a small literal cut, not the approximate leading digits. In the unpatched 467 chart the successive greedy E/L indices agree at ranks 62419 and 62444, with physical integer endpoints 779351 and 779699. Thus every ordered tape must pass through those two addresses. Each guard is strictly between the endpoints, so prefixes before the left endpoint and suffixes after the right endpoint are genuinely independent of the choice in this segment: any permissible local word extends by any such exterior prefix and suffix. The number of global compatible prefixes equals the local count times one common exterior factor.

For guards A=779381, B=779497, C=779689, the exact local counts after excluding subsets are:
| guard subset | local ordered words |
|---|---:|
| none | 168 |
| A | 42 |
| B | 42 |
| A,B | 6 |
| C | 84 |
| A,C |22-1=21|
| B,C |21|
| A,B,C |3|

A can occur only at ranks 62421,62422,62423; B only at 62425; C only at 62443. There is a forced intermediate interval: every rank 62426,...,62440 is fixed, with endpoints 779507 and 779657. In fact the local path word factors into an 84-choice left block (21 after either A/B exclusion, 3 after both) and an independent 2-choice right block (one after C exclusion); the fixed middle separates them. This is why adding the square deletion halves the compatible word count no matter which of the A/B restrictions was already present, whereas the A/B deletions do not factor. The complete state certificate still reads the entire difference diagonal: independence of the ordered-word count DOES NOT imply independence of Gilbreath apices. The square is the best of the three surviving singleton choices if the goal is to demand the least restrictive raw data.

## Replay and safety

Use the exact multiguard and prefixCount functions from the pinned Erdős note. Add an overflow check after writing v[0] in multiguard, just as in the original check function (all runs above pass): if(v[0]!==((c[j]-c[st.j])/2))throw Error("overflow"). Then replace the test harness starting at const W= with the following. Counts for range 479 through 467 were computed in the connector's JS runtime. The ordinary full compatible path count is factorized only at ranks where E=L, preserving both endpoints and the literal mod-4 tape. Each deepest apex is still checked in the separately retained scenario masks. No approximation, random sampling or equality of mere aggregate histograms is invoked.

```js
// Append to the source transducer from the linked note (before its const W= line).
const G=[779321,779381,779497,779689];
for(let cut of [499,491,487,479,467]){let r=multiguard(cut,G,20000000);console.log(r);if(r.stopped)throw Error("incomplete");if(r.safe.join()!==(cut===467?G.slice(1):G).join())throw Error("classification")}
for(let g of G.slice(1))console.log(prefixCount(467,g));
let c=[];for(let x=3;x<=M;x+=2)if(!f[x]||f[x]>467)c.push(x);
let E=new Int32Array(N+1),L=new Int32Array(N+1);for(let i=1,j=0;i<=N;i++){do{j++}while((c[j]^p[i])&2);E[i]=j}for(let i=N-1,j=L[N]=c.length-1;i>=0;i--){do{j--}while((c[j]^p[i])&2);L[i]=j}
let guards=G.slice(1),ids=guards.map(g=>c.indexOf(g)),ranks=ids.map(id=>{let a=[];for(let i=1;i<=K;i++)if(E[i]<=id&&id<=L[i]&&((c[id]^p[i])&2)===0)a.push(i);return a});
let left=Math.min(...ranks.flat())-1,right=Math.max(...ranks.flat())+1;while(E[left]!==L[left])left--;while(E[right]!==L[right])right++;
function local(drop){let row=[[E[left],1n]];for(let i=left+1;i<=right;i++){let next=[],k=0,acc=0n;for(let j=E[i];j<=L[i];j++)if(!drop.has(c[j])&&!((c[j]^p[i])&2)){while(k<row.length&&row[k][0]<j){acc+=row[k][1];k++}if(acc)next.push([j,acc])}row=next;}return row.reduce((a,b)=>a+b[1],0n)}
let counts=Array.from({length:8},(_,m)=>local(new Set(guards.filter((g,i)=>(m>>i)&1))));
if(counts.join()!=="168,42,42,6,84,21,21,3")throw Error("local counts");
console.log({ranks,left,right,endpoints:[c[E[left]],c[E[right]]],counts:counts.map(String),forced:Array.from({length:right-left+1},(_,i)=>left+i).filter(i=>E[i]===L[i]).map(i=>[i,c[E[i]]])});
```

The prefix-count equality and twice relation were also checked by returning the BigInt count rather than its abbreviated decimal representation. The local table supplies the independent exact explanation.

## Three archival routes
- [March S31 full Omega component analysis](https://github.com/eliottcassidy2000/math/commit/52de4df531ae304fd606c400ba524f70b2812e28) distinguishes genuine disjoint components of the full conflict graph from a truncated triangle-only graph. Here E=L proves a literal separator, so the *ordered-prefix* count factors, but the difference-state observer need not factor.
- [THM4850 square-sum weak-B prefix normalization audit](https://github.com/eliottcassidy2000/math/commit/d631a82235009afbaec906177d2c178deed12a78) shows that a prefix threshold depends on fixed endpoints. Here exact ranks and forced endpoints are retained before counting alternatives; no free endpoint change is admitted.
- [Erdős 600 scalar pinned Hall boundary components](https://github.com/eliottcassidy2000/math/commit/a82396b3b09a3c0242d6919b2833978bfeb78991) isolates independent components with one actual terminal trace; the fixed rank here is the analogous one-coordinate separator. The exact product witnesses raw-data cost, not a Hall optimization or a pointwise prime law.

The next test is the first cutoff below 467 where the three survivors separate again, followed by a finite hitting-set panel for the remaining bad windows. The infinite recurrent reset is still missing.
