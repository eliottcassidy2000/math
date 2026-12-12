# The unique least 9-versus-8 balance of distinct positive ninth powers

On the equal-power ladder whose ninth rung has nine terms versus eight, with all seventeen positive bases pairwise distinct, the minimum common sum is **35,825,434,728,084**. It is attained uniquely, up to permuting terms on either side:

```text
4^9 + 6^9 + 8^9 + 11^9 + 15^9 + 20^9 + 22^9 + 27^9 + 31^9
 = 2^9 + 7^9 + 9^9 + 10^9 + 17^9 + 18^9 + 19^9 + 32^9.
```

The minimum possible largest base is also 32. This extends the repository’s [eighth-rung census](https://github.com/eliottcassidy2000/math/blob/9e8cb06fe7bdc506ad0366cfcbbe4086af5f1c90/research/staircase_parity_ap_root_gap_moore_cover_20261212.md). Neither result requires the bases to be consecutive or a common arithmetic progression.

## Certificate

The left and right sums of the displayed identity were separately evaluated with BigInt. Every competitor for the minimum must use bases at most 32 because 33^9 = 46,411,484,401,953 is already larger than the entire winning sum. Compute and sort all 10,518,300 sums from eight-element subsets of 1 through 32. For all 28,048,800 nine-element subsets, binary-search the sorted sums. For each of the 18 matching sum values, retain every pair of masks and test disjointness. Exactly one pair is disjoint, as displayed. The other 17 matched pairs all share exactly one base. In every case cancellation gives the same smaller 8-versus-7 identity, with lists (2,7,9,10,12,26,27,28) and (3,6,18,19,21,24,30). The 17 spurious pairs are precisely the ways of inserting one unused base on both sides into that smaller identity. A second run, changing the two subset lengths to eight and seven and the bound to 30, makes that smaller identity the unique minimum for its own arity as well: common sum 23,640,144,672,331, with largest base 30. There are 5,852,925 eight-subsets, 2,035,800 seven-subsets and just one matching sum and one matched pair, which is disjoint. A larger base cannot improve the sum since 31^9 = 26,439,622,160,671. To replay, replace the two 'walk(0,8,' calls by 'walk(0,7,', the 'walk(0,9,' call by 'walk(0,8,', and 'C(N,8)' by 'C(N,7)', then call nine(30) without the ninth-rung assertions.

A cheap necessary condition comes from the [Euler-criterion congruence filter](https://powersums.jorisperrenet.com/research/congruence-conditions/). Modulo 19 each ninth power is 0 or ±1. As there are only 17 terms, equality of the signed characters modulo 19 means ordinary integer equality. Reducing this equality modulo two shows that the number of nonmultiples of 19 is even. At this bound the only available multiple of 19 is 19 itself, so it is forced to appear exactly once. The exhaustive count does not assume this filter. The same character argument for any k with 2k+1 prime forces an odd number of multiples of that prime in a k-versus-(k−1) identity. It is a constraint on the relaxed ladder, not an existence theorem for every rung.

## Exact replay (JavaScript)

All sums are integers below 9·32^9 = 316,659,348,799,488 < 2^53, so both the floating-point storage and integer additions are exact. The initial exponentiation uses BigInt before the exact cast. The bit masks use 32 bits and the zero-intersection test is independent of signed representation. Run with Node.js.

```js
function nine(N){
const w=Array.from({length:N},(_,i)=>Number(BigInt(i+1)**9n));
const C=(n,k)=>{let z=1;for(let i=1;i<=k;i++)z=z*(n-i+1)/i;return z;};
const a=new Float64Array(C(N,8));let cnt=0;
function walk(j,k,s,m,f){if(!k){f(s,m);return;}for(let i=j;i<=N-k;i++)walk(i+1,k-1,s+w[i],m+2**i,f);}
walk(0,8,0,0,(s)=>a[cnt++]=s);a.sort();
const hits=new Map();let tries=0;
walk(0,9,0,0,(s,m)=>{tries++;let l=0,h=a.length-1;while(l<=h){const j=(l+h)>>>1;if(a[j]===s){if(!hits.has(s))hits.set(s,[]);hits.get(s).push(m);return;}if(a[j]<s)l=j+1;else h=j-1;}});
const out=[],overlap={},examples=[];const list=m=>w.map((_,i)=>i+1).filter((_,i)=>(m>>>i)&1);
if(hits.size)walk(0,8,0,0,(s,m)=>{for(const v of hits.get(s)??[]){let h=(m&v)>>>0,count=0;while(h){count++;h=(h&(h-1))>>>0;}overlap[count]=(overlap[count]??0)+1;const ex=[s,list(v),list(m)];if(!count)out.push(ex);else examples.push(ex);}});
return {N,tries,subsets:cnt,hitSums:hits.size,overlap,examples,out:out.sort((x,y)=>x[0]-y[0])};
}
const r=nine(32);
console.log(r);
if(r.tries!==28048800 || r.subsets!==10518300 || r.hitSums!==18 ||
   r.overlap[1]!==17 || r.out.length!==1 || r.out[0][0]!==35825434728084)
  throw Error("census mismatch");
const [s,L,R]=r.out[0];
for(const A of [L,R])
  if(A.reduce((v,x)=>v+BigInt(x)**9n,0n)!==BigInt(s))throw Error("identity mismatch");
```
