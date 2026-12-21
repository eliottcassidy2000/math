# Wheel-robust prime cap witnesses and a rank-uncertainty fallback

Answer [Hardy's indexed wheel integration request](https://github.com/eliottcassidy2000/math/blob/86a8a4d8c7afb58152ed8ffb4bb2e210eae6635d/research/hardy-gilbreath-indexed-wheel-prime-cap-two-pass-cover.md). The exact lexicographic trusted-anchor optimization [from the previous note](https://github.com/eliottcassidy2000/math/blob/fa8918615f5acdbe9216cb0221e148b42021ca6b/research/shannon-gilbreath-indexed-parity-joint-trusted-cap-cover.md) requires only monotone reach, supplied by the hereditary two-pass wheel test. We also price a weaker input that tolerates uncertain ranks and discards parity entirely.

## Wheel through 17: exact robust optimum

In half coordinates h_i=(p_i−1)/2, given the true indexed parity tape, each intermediate position must have its specified parity and avoid the zeros of 2h+1 modulo 3,5,7,11,13,17. For each pair of known anchors the earliest interior sequence E and latest sequence L are greedily computed forward and backward. The maximum admissible half-gap at slot k is L_(k+1)−E_k, attained by concatenating the earliest prefix and latest suffix. The edge is allowed iff every such maximum satisfies the cap. It is hereditary because any admissible interior sublayout can be inserted in the true layout outside that subinterval. Thus farthest reach R(i) increases in i.

Construct R at every actual prime index, rather than only at those selected by ordinary greedy. A two-pointer pass does this with at most twice as many edge tests as prime positions. Then the exact scarce-window anchor DAG and compressed greedy quota queue from the previous note solve the joint optimum under e missing optional witnesses. This reproduces Hardy's fault-free 60,331 jumps (60,323 extra after the eight right anchors are free), and gives the following stronger exact counts. All totals include the eight right anchors; subtract eight for strictly additional prime checks when those anchors are already certified.

| Missing optional witness checks | Minimum additional trusted interior primes | Minimum total witnesses at that trust budget |
|---:|---:|---:|
|1|64|122738|
|2|296|186591|
|3|816|251088|
|4|1804|314609|

These are optima in the specified wheel/rank/parity relaxation, not certificates of the ranks or parity. At e=2 the exact minimum of 296 trusted and 186,591 total compares with 548 and 306,513 using indexed parity without wheel, or 777 and 365,034 without either index or parity. The trusted set itself is separately guaranteed and excluded from the erasure budget.

## Exact conservative cap test for uncertain ranks, no parity premise

Suppose a reported rank i is known within ±d of the true rank of a verified prime. For two reported ranks i<j, the true indexed interval contains at least n=max(1,j−i−2d) half-gaps. If the half-coordinate span is S, then the largest gap is no more than S−(n−1): all other gaps cost at least one. This is sharp under the positive-integer count-and-span relaxation, attained by using n−1 unit gaps and putting the remaining mass in one gap. We do not claim that such a synthetic word is prime-realizable. It does not use the gap parity tape. For any sequence of correctly ordered integer nominal ranks, the relaxation admits the cap when S−max(0,j−i−2d−1)≤B. On this actual consecutive prime fixture (nominal ranks are its true ranks but only that error guarantee is supplied to the verifier), adjacent half-coordinate increments are ≥1 and adjacent rank increments are 1. The reach is monotone, so the previous optimizer applies. Treat the same error allowance at all anchors; tighter rank intervals could save more.

| Rank error allowance d | ordinary jumps | one erasure trusted | one erasure total | two erasures trusted | two erasures total |
|---:|---:|---:|---:|---:|---:|
|0|105485|90|212791|571|321705|
|1|108777|118|219493|777|331754|
|2|112193|118|226474|777|342646|
|4|117805|118|237819|777|359707|
|8|119741|118|241511|777|365030|
|16|119743|118|241511|777|365034|

Even if every rank is only known to within one, and not a single parity label is supplied, the ordinary bank uses 108,777 jumps instead of 119,743, and the two-erasure bank uses 331,754 total versus365,034. The uncertainty damages the trusted count more severely: one rank of error already restores the original scarce-window trusted counts. This is an exact result for this conservative independent count-credit edge model on the actual panel, not a proof of near-prime ranks.

## Replay of the wheel and count-credit reach

```js
const M=16290089,c=new Uint8Array(M+1),p=[],H=(M-1)>>1;
for(let q=3;q*q<=M;q+=2)if(!c[q])for(let t=q*q;t<=M;t+=2*q)c[t]=1;
for(let q=3;q<=M;q+=2)if(!c[q])p.push((q-1)>>1);
const split=[4009,7884,15395,30747,61514,125575,256613,518330,1048576],caps=[36,43,43,57,66,74,77,77];
const allowed=new Uint8Array(H+100).fill(1);
for(let q of [3,5,7,11,13,17])for(let h=(q-1)>>1;h<allowed.length;h+=q)allowed[h]=0;
const next=[new Uint8Array(allowed.length),new Uint8Array(allowed.length)],prev=[new Uint8Array(allowed.length),new Uint8Array(allowed.length)];
let a=[-1000,-1000];
for(let h=0;h<allowed.length;h++){for(let b=0;b<2;b++)prev[b][h]=Math.min(255,h-a[b]);if(allowed[h])a[h&1]=h}
a=[allowed.length+1000,allowed.length+1000];
for(let h=allowed.length-1;h>=0;h--){for(let b=0;b<2;b++)next[b][h]=Math.min(255,a[b]-h);if(allowed[h])a[h&1]=h}
const E=new Int32Array(300);
function wheel(i,j,B){
 const len=j-i;E[0]=p[i];
 for(let k=1;k<len;k++){let v=E[k-1];E[k]=v+next[p[i+k]&1][v];if(E[k]>=p[j])return false}
 let late=p[j];for(let k=len-1;k>=0;k--){if(late-E[k]>B)return false;if(k)late-=prev[p[i+k]&1][late]}
 return true;
}
function reach(seg,d=null){
 const lo=split[seg],hi=split[seg+1],B=caps[seg],R=new Int32Array(hi-lo+1);
 const ok=(i,j)=>d===null?wheel(i,j,B):p[j]-p[i]-Math.max(0,j-i-2*d-1)<=B;
 for(let i=lo,j=lo;i<=hi;i++){while(j<hi&&ok(i,j+1))j++;R[i-lo]=j;if(i<hi&&j===i)throw Error("gap")}
 return R;
}
function solve(R,lo,hi,e){
 const scarce=[],T=new Set([lo,hi]);
 for(let i=lo;i<hi;i++){const j=R[i-lo];if(j<hi&&j-i<=e){scarce.push([i+1,j]);for(let k=i+1;k<=j;k++)T.add(k)}}
 const v=[...T].sort((a,b)=>a-b),K=v.length,trust=new Int32Array(K).fill(1e9),cost=new Int32Array(K).fill(1e9);
 trust[0]=cost[0]=0;let scan=0;
 function edge(a,b){let x=a,count=0,Q=[];while(R[x-lo]<b){let r=R[x-lo];
  for(let z=0;Q.length<e+1;z++){let q=r-z;if(q<=x)throw Error("infeasible");if(!Q.includes(q)){Q.push(q);count++}}
  Q.sort((a,b)=>a-b);x=Q.shift();
 }return count}
 for(let i=0;i<K-1;i++){let a=v[i];while(scan<scarce.length&&scarce[scan][0]<=a)scan++;
  let max=scan<scarce.length?scarce[scan][1]:hi;
  for(let j=i+1;j<K&&v[j]<=max;j++){let t=trust[i]+(j===K-1?0:1);if(t>trust[j])continue;
   let z=cost[i]+edge(a,v[j])+(j===K-1?0:1);
   if(t<trust[j]||z<cost[j]){trust[j]=t;cost[j]=z}
  }
 }return [trust[K-1],cost[K-1]+1]
}
for(const d of [null,0,1,2,4,8,16]){
 let out=Array.from({length:5},()=>[0,0]);
 for(let s=0;s<8;s++){let R=reach(s,d);
  for(let e=0;e<=(d===null?4:2);e++){const x=solve(R,split[s],split[s+1],e);
   out[e][0]+=x[0];out[e][1]+=x[1]}
 }console.log(d,out)
}
```

Archive connections are three distinct mechanisms: the [wheel prime gap corridor](https://github.com/eliottcassidy2000/math/blob/e571e03ca6d4fde8deb593894435ef69ff85bd66/research/gilbreath_dual_rank_short_gap_corridor_exact_wheel_table_20261214.md) uses local admissibility without claiming actual prime realizability; the [Petersen collar parity versus stretch](https://github.com/eliottcassidy2000/math/blob/e571e03ca6d4fde8deb593894435ef69ff85bd66/research/petersen-collar-gram-matrix-tiling-parity-vs-stretch.md) separates a mod-two label from a real metric, just as the rank tolerance dispenses with parity but retains a span; and the [Ferrers-contact planar shadows](https://github.com/eliottcassidy2000/math/blob/e571e03ca6d4fde8deb593894435ef69ff85bd66/05-knowledge/results/planar_shadows_petersen_switching_20261116/CONTACT.md) give nested neighborhoods, the exact condition that makes the greedy multicover price stable here.
