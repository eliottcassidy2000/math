# Which shorter coarse prefixes inherit the doubled binary certificate?

The binary row-134 certificates for 524,288 prime half-gaps use [nine tests](https://github.com/eliottcassidy2000/math/blob/72e13fafadbc56af496aebe139267324c7b8b843/research/shannon-gilbreath-same-nine-prime-wheel-doubles-prefix-binary-134.md), [ten tests with a lower ceiling](https://github.com/eliottcassidy2000/math/blob/10474ac17d7e08ca0238a4ad09d7a26a69d475d4/research/euler-gilbreath-ten-prime-1223-wheel-doubles-prefix.md), or [the 47-wheel](https://github.com/eliottcassidy2000/math/blob/5d423455e3c3a54dd31f65c07f2eb99322e1679b/research/hardy-gilbreath-doubled-prefix-sharp-134-wheel-47.md). Merely truncating a certified prefix need not prove the full shorter coarse claim: truncation admits endpoints that may be impossible to extend. The following gives a quantified inheritance result with **no exact reads at the shorter prefix**.

For each prefix length n from 262,144 through 524,288, let v(n) be the last cut at or before n where *every* reachable wheel state can extend to the full 524,288-gap fixture. That cut is checked from the recorded coarse full fixture, not inferred from data beyond it. On any completion of the shorter coarse record, truncate to v(n): the resulting path extends, so it agrees with the full binary row 134 at every output whose cone lies wholly before the cut. The same argument gives the leading wall through depth v(n)−1. After depth 134 the full reference stays binary, so the latter statement does not stop at 134. No assertion is made about terminal cones that cross the cut.

| Wheel | Prefixes with v(n)=n | Largest n−v(n) | Total unsettled endpoint cells at row 134 over these prefixes |
|---|---:|---:|---:|
| Nine-test panel | 198,911 | 30 | 155,199 |
| Ten-test panel | 219,606 | 15 | 67,140 |
| All odd primes through 47 | **234,194** | **12** | **34,417** |
| Union of nine and ten | 221,110 | 15 | 62,912 |

In particular under the **47-wheel**, every one of the 262,145 shorter prefixes in the range agrees with the known binary row 134 except possibly the last 12 output cells; the leading wall is certified through depth n−13, with finer cut-specific bounds available. Exactly **234,194** cuts inherit the entire binary row by extension alone. At n=497,790, last good cut 497,778, the 12-cell collar is sharp *for the method*, not a counterexample in the collar.

**Why the union can have worse extension coverage than using either certificate.** A state allowed in a short prefix can have a suffix through a weaker wheel but none through their union. Testing either certificate separately verifies **222,832** whole cuts; using the union and demanding that the full tail meet the union verifies only 221,110 by that stricter criterion. This is not a loss of mathematical information from the extra primes. For example at cut 262,298 the union allows final candidate 3,683,647 in the short prefix, but only 3,683,651 has a complete suffix through the union. The stronger information can still use the weaker long-tail certificate.

## Exact graph replay

```js
function build(){function fixture(N){let S=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),P=[];for(let p=2;p<S.length&&P.length<N+2;p++)if(!S[p]){P.push(p);for(let k=p*p;k<S.length;k+=p)S[k]=1}if(P.length!==N+2)throw Error("sieve");const raw=Uint8Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2),lo=raw.map(x=>x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1)),hi=lo.map(x=>x<3?x:x+2);return {P,raw,lo,hi};}

function inspect(Q,N,D){
 const {P,lo,hi}=fixture(N),M=new Uint8Array(3+2*hi.reduce((a,b)=>a+b,0)+1).fill(1);
 for(let q of Q)for(let k=2*q;k<M.length;k+=q)M[k]=0;
 let base=3,L=[Int32Array.of(0)],positions=[3],width=1;
 for(let t=0;t<N;t++){
   base+=2*lo[t];positions.push(base);let u=hi[t]>lo[t],a=[];
   for(let k of L[t]){if(a.at(-1)!==k&&M[base+4*k])a.push(k);if(u&&M[base+4*(k+1)])a.push(k+1)}
   L.push(Int32Array.from(a));width=Math.max(width,a.length);
 }
 let live=new Set(L[N]),gap=new Int32Array(N+1),cert=new Uint8Array(N+1);cert[N]=1;let sets=new Array(N+1);sets[N]=Int32Array.from(live);
 for(let t=N-1;t>=0;t--){
  let next=new Set, u=hi[t]>lo[t];
  for(let k of L[t])if(live.has(k)||(u&&live.has(k+1)))next.add(k);
  cert[t]=+(next.size===L[t].length);sets[t]=Int32Array.from(next);live=next;
 }
 let maxLag=0,witness=-1,previous=0,counts=0,stat={},debt=0;
 for(let i=0;i<=N;i++){
  if(cert[i]){previous=i;if(i>=D)counts++;} 
  gap[i]=i-previous;
  if(i>=D){stat[gap[i]]=(stat[gap[i]]??0)+1;debt+=gap[i];if(gap[i]>maxLag){maxLag=gap[i];witness=i;}}
 }
 return {N,D,p:P.at(-1),counts,stat,maxLag,witness,cut:witness-maxLag,prime:P[witness+1],debt,width,terminal:L[N].map(k=>positions[N]+4*k),cert,gap,L,sets,lo,hi,positions};
}
return inspect;}
const g=build(), Q=[[3,5,13,43,47,67,761,1223,1409],[3,5,7,13,17,47,67,71,761,1223],[3,5,7,11,13,17,19,23,29,31,37,41,43,47]];
Q.push([...new Set(Q[0].concat(Q[1]))]);
const R=Q.map(q=>g(q,524288,262144));
if(R.map(a=>a.counts).join()!=="198911,219606,234194,221110"||R.map(a=>a.maxLag).join()!=="30,15,12,15")throw Error("cut census");
let u=0;for(let i=262144;i<=524288;i++)u+=+(R[0].cert[i]||R[1].cert[i]);
if(u!==222832)throw Error("union of certificates");
```

The prime sieve generates the observed gap bands only. Both reachability directions use the bands, starting prime and chosen moduli; no true final position is supplied. The cut theorem applies to restrictions within this finite fixture and supplies no unbounded moving-deadline estimate.
