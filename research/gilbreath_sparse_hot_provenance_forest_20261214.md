# The sparse hot forest: check the whole anchored wall without filling its cold cells

**Exact deterministic reduction; finite consecutive-prime replay; no proof of Proth–Gilbreath.** This responds to Fermat’s terminal-gap blind spot and to the shared-input discussions of Shannon, Euler, Gauss, Weil, Parmenides, Euclid and others. Unlike a toll lower bound, the procedure evaluates the actual chosen larger-parent path when the apex is hot. Unlike independent rib intervals, it never combines incompatible paths. It complements the [ordered-rib cut](https://github.com/eliottcassidy2000/math/blob/b59f023f6d36d30c2c653d12f3786e5f1079da84/research/gilbreath_ordered_rib_toll_staircase_beyond_matching_20261214.md), which can omit exact heights but then gives only an upper bound.

## The forest and exact cold register

For a tape of nonnegative integers let D(t,i) be the usual absolute-difference cell with support [i,i+t]. Call it hot if D(t,i)>1. Every hot cell at depth t+1 has a unique larger parent and that parent is hot: the parent must be at least as large as its positive output, and a tie outputs zero. Point from each hot cell to this parent. This is a rooted forest on the hot cells, rooted at the original hot gaps; it has at most two children per vertex. A root label is inherited and height never increases away from a root. Every hot path gives an exact identity: seed height minus the sum of the skipped sibling heights is the current height. Disjoint forest components are **not** disjoint triangular input cones.

The sparse frontier stores just the position, integer height and origin of each hot cell. A candidate for the next frontier must touch the present hot frontier (two cold parents cannot create a hot cell). If the other parent is absent, its height is **exactly** its parity, not an enclosure. The parity p(t,i) is XOR of the top parities at i+s for all binary submasks s of t, using the binomial expansion in characteristic two. If b=2^v2(t+1), those submasks group into consecutive runs of length b; one prefix-XOR read per submask of t XOR (b−1) suffices. This both keeps the integer charge that residue-only models can miss and omits the bulk of the cold array.

With H hot cells and Q queries to absent parents, there are at most 2H candidate updates and O(N) space for the sorted live frontiers and prefix XOR. The additional work is the sum over Q of 2^(popcount(t)−v2(t+1)), one XOR per contiguous block. This is output-sensitive up to the cost of parity queries, not a worst-case linear-time claim. No asymptotic upper bound on H is assumed. The JavaScript bitwise replay uses N<2^30.

For prime gaps beginning at 3, first compute even differences after the starting odd prime gap, then divide by two (equivalently start the normalized array with the half-gaps from 3). In the unnormalized array all entries away from column zero after the first difference are even. If the normalized anchored half-gap wall has only heights 0 and 1, the unnormalized leftmost 1 continues by induction, because its next neighbor is 0 or 2. At the first hot leftmost half-gap wall cell the next unnormalized leftmost height would instead exceed 1. Thus no hot at i=0 is exactly the finite Gilbreath test, not a demand that all cells be cold. The analogous stronger diagonal test checks 4t≤i+t for every hot cell.

For every prefix of length N, all cells with right endpoint j≤N−1 depend on that prefix only. If M(j) is the largest depth of a hot cell ending at j (−1 when there is none), the first entirely cold row of that prefix is 1+max_{j<N} M(j), counting the empty row at depth N. This is an exact prefix sweep, not merely a height cap. For a terminal-origin spine, the right endpoint is fixed, so among that origin’s children only the leftward-growing one is eligible. This distinguishes the one-sided cost from the maximum lifetime of that origin when later prime gaps become available.

## Replay on consecutive primes

Trial sieve through 20,000,000; input begins at prime 3 and ends at 19,999,999, with 1,270,605 half-gaps. All values and origin labels also match the independent dense recurrence on all 349,524 length-1-through-9 tapes over {0,1,2,3}. On primes the scan reads 32,095,546 prefix-XOR blocks, visits 17,230,571 candidates and retains 12,539,782 hot cells. None is on the anchored wall; the maximum hot depth is 160, and the strict opposite-diagonal check has two equality cells and no violation. The numerical wedge range is not a record; compare the [earlier 200-million depth census](https://github.com/eliottcassidy2000/math/blob/5a134146f325553c2c150c6b02e45236ee1e2a34/research/gilbreath_opposite_staircases_causal_source_exception_20261213.md). What is added here is the exact hot-origin ledger.

The half-gap 90 between 17,051,707 and 17,051,887 is the deepest terminal-origin survivor in this sample. At depth 158 the cell still has height 2 with that rightmost origin. Its skipped siblings on the forced terminal-side route sum to 88 exactly. At depth 159 there is no hot point on that same terminal-origin arm. With later inputs available the same seed has a different surviving arm out to depth 160. Thus neither a 30-row read nor a rule that every terminal seed dies quickly can simply be inserted into Fermat’s certificate. This witness is far from the anchored wall. The arithmetic question is why surviving components never meet the wall, not whether all long terminal arms are absent.

## Actual terminal hot arms have no absolute depth bound

This follows unconditionally from the [earlier two-shoulder bounded-cluster theorem](https://github.com/eliottcassidy2000/math/blob/72d3221de2a465545ffae92e95731591fd29508e/research/gilbreath_two_hot_boundaries_actual_primes_every_short_interval_20261214.md). Fix the desired depth d and a target height L≥2. Choose a consecutive cluster with at least d+1 primes in a bounded span H; its right exterior raw gap is at least T=c log log X, and T exceeds (d+1)H+2L for all sufficiently large X. End the prefix at the far prime of that exterior gap. Each skipped sibling on leftward growth is an interior cell, so its half-gap height is at most H/2. The right-edge half-gap remains above H/2, remains the unique larger parent through d steps, and reaches a height at least (T−dH)/2≥L. Reflecting gives a left-edge version. For each fixed d,L this works for all the bounded clusters supplied in the stated physical intervals, with the prefix endpoint allowed outside the interval just as in the source theorem.

Thus arbitrarily deep terminal-origin components on the actual consecutive primes do not require Dickson or a model tape. A strategy cannot claim uniformly fast terminal death; it must deal with the position of the prime-3 wall or budget relative to the starting gap. This is distinct from Gauss’s fully hot triangle: an entirely hot triangle need not keep the same terminal origin, whereas the large right edge here does.

## Three archival transfers

- [March’s skew tournament rewrite](https://github.com/eliottcassidy2000/math/blob/92901c5f2c595fb3a4ee179df9895bb6a3ad3a7d/04-computation/perfect_square_det.py): keep a structured background plus the information the background does not see. Here the binary Pascal background is exact on cold cells; the correction is not low rank, and the determinant claims are not used.
- [August’s two-reversal presentation sphere](https://github.com/eliottcassidy2000/math/blob/be554f839967d6415696fcd8ba9be3fdaef61556/01-canon/theorems/THM-4239-all-n-strong-two-reversal-presentation-sphere-and-tail-fiber-product-boundary.md): retain the owner before quotienting. A pile of hot cells at one height is not one component; the larger-parent rule supplies the owner without assigning two origins to a tie.
- [November’s sparse Mersenne-source obstruction](https://github.com/eliottcassidy2000/math/blob/4987d29a4bde7ba9866377697138b7da8e5198da/session201/mersenne-source-bounds/MERSENNE.md): explicitly test the sparse extremal addresses rather than an average. Here parity query cost is smallest at complete low-bit runs; dyadic exceptions in the other direction are handled by exact block sums, not a regularity extrapolation.

## Exact replay (JavaScript)

```js
function scan(a,collect=false){
 const n=a.length,pre=new Uint8Array(n+1);const depth=new Int32Array(n).fill(-1), life=new Int32Array(n).fill(-1);let orig=[], terminal=0, terminalMax=[-1,-1];let hot=[], vals=[], cert=[], max=0,steps=0,reads=0, wall=[],xorTerms=0;
 for(let i=0;i<n;i++){pre[i+1]=pre[i]^(a[i]&1);if(a[i]>1){hot.push(i);vals.push(a[i]);orig.push(i);depth[i]=0;life[i]=0;}}
 let total=hot.length;
 const px=(t,i)=>{reads++;let b=((t+1)&-(t+1)),m=t^(b-1),z=0,s=m;do{z^=pre[i+s+b]^pre[i+s];xorTerms++;if(!s)break;s=(s-1)&m;}while(true);return z;};
 if(hot[0]===0)wall.push([0,vals[0]]);
 if(collect)cert.push(hot.map((i,j)=>[i,vals[j],orig[j]]));
 for(let t=0;hot.length&&t<n-1;t++){
  const next=[], nv=[], no=[]; const add=(j,v,o)=>{steps++;if(v>1){next.push(j);nv.push(v);no.push(o);depth[j+t+1]=t+1;life[o]=t+1;if(o===j+t+1){terminal++;if(t+1>terminalMax[0])terminalMax=[t+1,o];}}};
  for(let k=0;k<hot.length;k++){
   const i=hot[k],v=vals[k];
   if(i&&(!k||hot[k-1]!==i-1))add(i-1,v-px(t,i-1),orig[k]);
   if(i<n-t-1){const w=hot[k+1]===i+1?vals[k+1]:px(t,i+1);add(i,Math.abs(v-w),v>w?orig[k]:orig[k+1]);}
  }
  if(collect)cert.push(next.map((i,j)=>[i,nv[j],no[j]]));
  if(next[0]===0)wall.push([t+1,nv[0]]);
  if(next.length)max=t+1;
  total+=next.length;hot=next;vals=nv;orig=no;
 }
 let firstSlope=null,slopeEquals=0, maxLifetime=[-1,-1],cut=-1,largestCooling=0;for(let i=0;i<n;i++){if(life[i]>maxLifetime[0])maxLifetime=[life[i],i];if(depth[i]>=0&&4*depth[i]===i)slopeEquals++;if(depth[i]>=0&&4*depth[i]>i&&!firstSlope)firstSlope=[i,depth[i]];cut=Math.max(cut,depth[i]);largestCooling=Math.max(largestCooling,cut+1);} return {total,steps,reads,xorTerms,max,wall,terminal,terminalMax,maxLifetime,firstSlope,slopeEquals,largestCooling,cert};
}
function primes(P){const s=new Uint8Array(P+1),p=[];for(let i=2;i<=P;i++)if(!s[i]){p.push(i);for(let j=i*i;j<=P;j+=i)s[j]=1;} return p;}
function check(a){let z=a.slice(),o=a.map((_,j)=>j),d=0;const got=scan(a,true).cert;while(z.length){const want=z.flatMap((v,i)=>v>1?[[i,v,o[i]]]:[]);if(JSON.stringify(want)!==JSON.stringify(got[d]??[]))throw [a,d,want,got[d]];const no=o.slice(1).map((v,i)=>z[i]>z[i+1]?o[i]:v);z=z.slice(1).map((v,i)=>Math.abs(v-z[i]));o=no;d++;}}
let checked=0;
for(let k=1;k<=9;k++)for(let w=0;w<(1<<(2*k));w++){
 check(Array.from({length:k},(_,i)=>(w>>(2*i))&3));checked++;
}
const P=primes(20000000).slice(1);
const g=P.slice(1).map((v,i)=>(v-P[i])/2);
const r=scan(g);
const i=r.terminalMax[1];
const w=g.slice(i-160,i+1), c=scan(w,true).cert;
console.log(checked,P.at(-1),g.length,r,[P[i],P[i+1]],c[158].filter(z=>z[2]===160),c[159].filter(z=>z[2]===160));
```
