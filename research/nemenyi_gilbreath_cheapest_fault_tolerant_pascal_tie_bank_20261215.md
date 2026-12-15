# Choosing the cheapest fault-tolerant Gilbreath tie bank

The [Pascal pairing distance rule](https://github.com/eliottcassidy2000/abstract-structures/blob/493d449d3e1dc02ecb283e7410584a3a04167d6a/abstract-concepts/pascal-pair-min-sum-exact-suffix-error-radius.md) evaluates a bank already supplied; the [full-rank mask enumeration](https://github.com/eliottcassidy2000/math/blob/c7a31409a5ef14b5af76c2fa4190047d6a8138e8/research/gilbreath_pascal_full_rank_mask_reliability_20261215.md) counts choices but does not price them. We solve the inverse design problem: given the named reports available at known prices, find an exact cheapest sub-bank guaranteeing any prescribed modular error and erasure protection.

## Setup and selection theorem

For a Pascal board of M=2^k residue addresses and suffix width 1≤r≤M, the bit at offset j<r is read at row v precisely when j is a bit submask of v. At each residue there can be multiple available reports with independent nonnegative costs. Taken over all selected reports, a nonzero bit word has a weight (the number of selected reports where it is 1), and the least such weight is distance. Choose a target D≥1. For example, D=2e+u+1 guarantees correction of e bad reports and u missing reports in the modular observation model with supplied addresses; the same bound supports bit lifting for a finite integer range, using the original signed equations at each step.

Make a cost array C_v(k) at each leaf: minimum cost for at least k copies, obtained by summing the k cheapest in that lane, or ∞ if unavailable. Keep k=0,…,D only. Put H=M/2 and pair addresses v and v+H. Replace array pair A,B by

```
r ≤ H:   C(k) = min_{a+b≥k} [ A(a)+B(b) ]; recurse at width r.
r > H:   C(k) = min_{a,b≥k; a+b≥D} [ A(a)+B(b) ]; recurse at width r−H.
```

The final one-lane cost C(D) is the exact optimum; saved choices reconstruct a bank. The minimizations can be scanned on the lines a+b=k and a+b=max(D,2k), respectively, since costs are nonnegative and monotone in requested counts. The total arithmetic bound after sorting the lanes is O(MD²), independent of the magnitudes of the costs and depths.

**Proof.** The code at width r≤H evaluates a word twice, so the two multiplicities add. Above half width, a word has form (u,u XOR v), with u an arbitrary H-bit word and v in the smaller code of width r−H. If v=0, the cheapest nonzero word uses one pair and costs its sum. If v≠0, choose the cheaper endpoint of every pair where v=1 and neither endpoint elsewhere. Thus above half width every pair sum must be at least D, and the code supported by the pairwise minima must itself have distance at least D. A lower quota k on a pair minimum means both endpoints supply at least k; this gives the displayed recurrence, with independent sub-banks at each pair. The recurrence is exact for “at least” quotas: any feasible choice gives its actual sums or minima, and any assembled larger quota can only increase distance. Counts above D can first be capped at D without compromising any distance-D design, since any codeword touching a capped coordinate already gets weight at least D there. This also proves the claimed finite domain of the recursion.

## Replay on one actual prime edge

At terminal prime **71387**, price a tie at depth d by d itself. This is an additive acquisition proxy, not a count of shared comparisons in overlapping cones. Enumerate all actual right-edge tie depths, then select among them. For comparison, sequential acquisition keeps every tie from depth 1 until it first attains the target distance. Some cheapest banks do use a later tie than that sequential cutoff; neither the objective nor the theorem minimizes max depth.

| Erased suffix width | Target distance | Optimal reports | Optimal total depth | Sequential reports | Sequential total depth |
|---:|---:|---:|---:|---:|---:|
| 767 | 3 | 1538 | 2717706 | 3526 | 12310272 |
| 511 | 5 | 1535 | 2657214 | 3466 | 11894555 |
| 479 | 7 | 1984 | 4232352 | 3464 | 11880802 |
| 255 | 9 | 1279 | 1747378 | 2418 | 5767168 |

In the width-511 case both designs even have the same deepest mark (6877), yet optimized selection cuts total price by more than a factor of four. This is *design after the ties are known*. The comparison signs, the relevant marked ties, and the actual earlier labels remain supplied; no conclusion about where ties occur or the next wall value follows.

The [exact/noisy-trace atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) distinguishes whether a read is uniquely decodable from what it costs to acquire. Here both arbitrary distance protection and additive mark selection can be optimized without enumerating actual subsets. Independent exhaustive replay checks 2,400 small priced banks against all their sub-banks.

```js
function design(lanes,r,D){let w=lanes.map(xs=>{let a=xs.slice().sort((a,b)=>a-b),c=[0];for(let k=1;k<=D;k++)c[k]=c[k-1]+(a[k-1]??Infinity);return {cost:c,emit:(k)=>a.slice(0,k)};});
while(w.length>1){let H=w.length/2,high=r>H,v=[];for(let x=0;x<H;x++){let a=w[x],b=w[x+H],c=Array(D+1).fill(Infinity),I=[],J=[];
 for(let k=0;k<=D;k++){const tot=high?Math.max(D,2*k):k;const lo=high?Math.max(k,tot-D):0,hi=high?Math.min(D,tot-k):k;for(let i=lo;i<=hi;i++){let j=tot-i,z=a.cost[i]+b.cost[j];if(z<c[k]){c[k]=z;I[k]=i;J[k]=j;}}}
 v.push({cost:c,emit:k=>a.emit(I[k]).concat(b.emit(J[k]))});}
 if(high)r-=H;w=v;}
 return [w[0].cost[D],Number.isFinite(w[0].cost[D])?w[0].emit(D):[]];}
function dist(w,r){if(w.length===1)return w[0];let H=w.length/2,s=[],m=[];for(let i=0;i<H;i++){s.push(w[i]+w[i+H]);m.push(Math.min(w[i],w[i+H]));}return r<=H?dist(s,r):Math.min(Math.min(...s),dist(m,r-H));}
let seed=731;const rand=n=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return (seed>>>8)%n;};
for(let z=0;z<2400;z++){let M=1<<(z%4),r=1+rand(M),D=1+rand(6),xs=Array.from({length:1+rand(10)},()=>[rand(M),1+rand(11)]),lanes=Array.from({length:M},()=>[]);for(let [j,c] of xs)lanes[j].push(c);let best=Infinity;
 for(let mask=0;mask<2**xs.length;mask++){let w=Array(M).fill(0),sc=0;for(let j=0;j<xs.length;j++)if(mask>>j&1){w[xs[j][0]]++;sc+=xs[j][1];}if(sc<best&&dist(w,r)>=D)best=sc;}
 let [actual,chosen]=design(lanes,r,D);if(actual!==best||(actual<Infinity&&chosen.reduce((a,b)=>a+b,0)!==best))throw Error("bad cost "+z);}
console.log("2400 exhaustive small bank comparisons");
const B=new Uint8Array(71400),p=[];for(let q=2;q<B.length;q++)if(!B[q]){p.push(q);for(let j=q*q;j<B.length;j+=q)B[j]=1;}
const a=new Int32Array(p.length),ts=[];for(let n=0;n<p.length;n++){let x=p[n],y=a[0];a[0]=x;
 for(let d=1;d<=n;d++){let v=a[d],s=x-y;x=s<0?-s:s;if(!x&&p[n]===71387)ts.push(d);a[d]=x;y=v;}
 if(p[n]===71387)break;}
for(let [r,D] of [[767,3],[511,5],[479,7],[255,9],[128,10]]){let M=1;while(M<r)M*=2;let lanes=Array.from({length:M},()=>[]);for(let t of ts)lanes[t&(M-1)].push(t);
 let [best,chosen]=design(lanes,r,D),w=Array(M).fill(0),sc=0,i=0;
 while(i<ts.length&&dist(w,r)<D){let t=ts[i++];w[t&(M-1)]++;sc+=t;}
 let chosenW=Array(M).fill(0);for(let t of chosen)chosenW[t&(M-1)]++;
 if(Number.isFinite(best)&&dist(chosenW,r)<D)throw Error("certificate");
 console.log({r,D,best,count:chosen.length,max:Math.max(...chosen),prefixCost:sc,prefixCount:i,prefixLast:ts[i-1]});
}
```
