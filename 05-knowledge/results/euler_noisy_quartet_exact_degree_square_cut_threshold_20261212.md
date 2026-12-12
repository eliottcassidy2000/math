# Noisy quartet thresholds fall to 392, or 128 in the favorable residues

For n nonroot labels and N=binom(n,2), the minimum budget is exactly ceil(dN/2) for all feasible d>=2 when n>=392, and already when n>=128 in residues n=0,1 mod 4. This improves [Hadamard's interval cut thresholds](hadamard_noisy_quartet_middle_band_interval_cuts_20261212.md), which were 624 and 238. The count protects arbitrary comparison assignments up to reversal, hence also covers the total-order fiber. The proof leaves some smaller middle-band sizes open.

Keep the reference Hamilton cycle, reserved edge cover, and random remaining Hamilton cycles of the linked proof. Two changes improve its expectation.

## Full line-graph cut reading by exact degree squares

A smaller side of size a is an a-edge graph on the underlying n labels. Its comparison boundary in L(K_n) is

    T = 2a(n-1) - sum_v deg(v)^2.

By the original [Ahlswede–Katona theorem](https://real.mtak.hu/21103/1/paper_37.pdf), the maximum squared-degree sum is attained by the quasi-complete or quasi-star graph. (The counted adjacent pairs differ from half this objective by the fixed term a.) Write a=binom(x,2)+t with 0<=t<x. The quasi-complete square sum is x(x-1)^2 + 2t(x-1)+t+t². For the quasi-star take the complement of the quasi-complete at N-a, transforming its square sum z to z+n(n-1)^2-4(n-1)(N-a). Subtract their maximum from 2a(n-1), obtaining the exact universal lower bound T_a.

Put R=n-2, M=n-4. If x cycles meet the cut at least four times, the full boundary is at most 2R+(2a-2)x. One reserved cycle may account for one such cycle, and the reference cycle does not (we only test its intervals). Therefore among the M other cycles at least

    b_a=max(0, ceil((T_a-2R)/(2a-2))-1)

hit the interval. With s=(d-3)/2 extra cycles sampled the probability of missing it is at most binom(M-b_a,s)/binom(M,s).

## The edge cover is a random filter before the interval count

For even N try both perfect matchings of the reserved cycle uniformly. A nontrivial cut is crossed by the reserved cycle, so at most one matching can miss it. An odd-size side cannot be missed by any perfect matching at all. There are at most N intervals on the reference cycle for each a, or N/2 cut partitions when a=N/2. Thus the expected surviving count at a is at most N/2 for even a, or N/4 at the tie, or zero for odd a.

For odd N rotate the standard cover (one three-vertex path and otherwise disjoint edges) uniformly on the reserved cycle. Each reserved edge is present with probability (N+1)/(2N). A nontrivial cut therefore survives with probability at most (N-1)/(2N), giving at most (N-1)/2 expected intervals of a given size. In addition, an odd side missed by the cover must contain its three-vertex component, so for each cover the corresponding number is at most a (each such interval contains a chosen vertex of the triple). Use the smaller of these two bounds for odd a.

Weight each of these counts by its size-specific miss probability and sum over a>d. If the sum is below one, some edge cover and cycle selection solve every cut. The construction can choose the edge cover minimizing the explicit weighted set of surviving intervals and then use conditional expectations for the cycles. The minimum-degree argument already handles a<=d. The endpoint event is monotone as d increases beyond the low band: fewer sizes need consideration, and the probability at each surviving size only decreases.

## Exact finite audit

Check just the first odd distance above the known low band for each n below 624; use the linked theorem from 624 onward. All binomial arithmetic is integer. In residues 0,1,2,3 mod 4 the last failures of this sufficient bound below 624 are respectively 124,125,390,391. In particular *every* n>=392 passes or is covered by the earlier theorem.

```js

function binom(n,k){if(k<0||k>n)return 0n;let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z;}
function quasi(n,a){let x=Math.floor((1+Math.sqrt(1+8*a))/2);while(x*(x-1)/2>a)x--;while((x+1)*x/2<=a)x++;const t=a-x*(x-1)/2;return x*(x-1)*(x-1)+2*t*(x-1)+t+t*t;}
function bound(n){
 const h=n>>1, low=h%2?(h+1)>>1:h+1, d=low+(low%2?2:1), k=(d-3)>>1;
 const N=n*(n-1)/2,R=n-2,M=n-4;
 const C=Array.from({length:M+1},(_,j)=>binom(j,k));let w=0n;
 for(let a=d+1;2*a<=N;a++){
  if(N%2===0&&a%2)continue;
  const z=Math.max(quasi(n,a),quasi(n,N-a) + n*(n-1)**2 -4*(n-1)*(N-a));
  const cut=2*a*(n-1)-z;
  const b=Math.max(0,Math.ceil((cut-2*R)/(2*(a-1)))-1);
  // Weights doubled: choose the cover with the best weighted deletion.
  const w2=(N%2&&a%2)?Math.min(2*a,N-1):(2*a===N?N/2:N-(N%2));
  w+=BigInt(w2)*C[M-b];
 }
 return {n,d,ok:w<2n*C[M],ratio:Number(w)/Number(2n*C[M])};
}
const F=[];
for(let n=22;n<624;n++)if(!bound(n).ok)F.push(n);
const last=[0,1,2,3].map(j=>F.filter(x=>x%4===j).at(-1));
if(JSON.stringify(last)!=='[124,125,390,391]')throw Error(last.join());
console.log(last);
```
