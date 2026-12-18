# Six distinct slots give effective Pollock radix 775/4

The [sparse-gap ladder](https://github.com/eliottcassidy2000/math/blob/4ac63e1366dd3526f4c17a338cfac0621a22aeb8/research/pollock-sparse-digit-gap-ladder.md) grows a consecutive interval using a finite fixed-moment bank with smallest and largest outputs separated by W and all successive gaps at most g. This note gives a **six-distinct-slot bank with radix 775/4 = 193.75**. It improves the earlier eight-distinct-slot bound to

    6 log_(775/4) M + O(1)

positive, pairwise distinct tetrahedral summands per integer in some consecutive interval of length M, with both input moments fixed across the interval and total index O(M^(1/3)). The leading coefficient of log M is about 33% smaller than the eight-slot radix-108 coefficient. This is a growing-slot construction, not a six-term or five-term covering theorem.

## Exact banks

For F(x)=(x³−x)/6, take six distinct positive indices with sum 185 and squared sum 7759. There are 1,139 sorted index lists and 864 different totals in the full fiber. The chain from **59,347 through 65,515** contains 605 different totals; its largest gap is 32 and its width is 6,168. If a list contains x=1, translate the full block by one to get strictly positive summands, preserving every difference as explained below.

A few independently checked comparisons, all optimal *within the indicated fiber*:

| Slots | Distinct? | (sum, square sum) | Best chain | Gap | Effective radix |
|---|---|---|---|---:|---:|
| 7 | no | (91,1629) | 5164–5986 | 12 | 69.5 |
| 8 | yes | (124,2730) | 11219–12182 | 9 | 108 |
| 6 | yes | (185,7759) | 59347–65515 | 32 | 775/4 |
| 7 | yes | (171,6287) | 42857–47836 | 12 | 4991/12 |
| 8 | yes | (151,4305) | 22899–25841 | 6 | 1474/3 |

The six-slot bank gives the best slot coefficient among these particular witnesses; there is no assertion of global optimality over sums and square sums. In particular this does not convert the [five-slot dimension obstruction](https://github.com/eliottcassidy2000/math/blob/853c2e16af08ea18fada1beda302bab9ec4eabcc/research/pollock-fixed-moment-fiber-slot-and-parity-barriers.md) into an unbounded single-block construction with six slots.

## Exact optimizing algorithm and interval construction

Sort the distinct output totals. View adjacent totals as a path with each edge weighted by its gap, a degree-two model that retains actual missing heights. For a gap budget g, the widest admissible chain is a full connected component of the path after deleting edges weighted >g. Sort the edges by weight and merge their components, storing interval endpoints. Between consecutive edge weights the optimal width is unchanged and the ratio W/g only decreases. Undersized components seen during the processing of ties cannot beat their final merged component. Compare ratios by cross-multiplication, not floating point. This proves the stated optimality claims on the full fibers rather than just exhibiting favorable paths.

Under x↦λx+a with integral λ>0, the coefficients of x², x, and 1 in F(λx+a) contribute the same amounts to all lists in a given fiber. Thus differences multiply by λ³ and the new first two moments are still fixed. Start with any finite consecutive distinct-phase bank of length ≥32, e.g. obtain one by iterating the earlier [13-consecutive-output construction](https://github.com/eliottcassidy2000/math/blob/42f61a2e34e85bfa843376085c9f025716d2be22/research/pollock-variable-scale-fifteen-digit-bank-and-distinct-thirteen.md). If the current interval contains L≥32 integers, use λ=⌊(L/32)^(1/3)⌋. Consecutive shifted copies of the current interval then overlap or are adjacent. The new interval contains L+6168λ³ integers. The relative error from multiplying by 775/4 is O(L^(-1/3)); because the lengths already grow geometrically, those relative errors are summable. The block count is log_(775/4) M+O(1). Translate each block just beyond the previous maximum index; cumulative translations and scales cost only O(M^(1/3)) because the scales also grow geometrically up to constant factors. This gives globally positive distinct summands. The cube-root order is necessary for any fixed-index-sum bank covering M consecutive heights, since its total cube sum is at most the cube of its total index.

## Replay

```js

function fiber(k,S,Q,distinct){
 const O=new Map();let nodes=0,rows=0;const tuple=[];
 function go(a,n,s,q,c){
  nodes++;
  if(!n){if(!s&&!q){const j=(c-S)/6;if(!O.has(j))O.set(j,tuple.slice());rows++;}return;}
  if(q*n<s*s||s<n*a+(distinct?n*(n-1)/2:0)||q>Math.pow(s-a*(n-1),2)+(n-1)*a*a)return;
  for(let x=a;x*n<=s&&x*x<=q;x++){tuple.push(x);go(x+(distinct?1:0),n-1,s-x,q-x*x,c+x**3);tuple.pop();}
 }
 go(1,k,S,Q,0);
 return {a:[...O.keys()].sort((x,y)=>x-y),O,nodes,rows};
}
function optimize(a){
 const Q=a.slice(1).map((x,i)=>[x-a[i],i]).sort((x,y)=>x[0]-y[0]);
 const root=Int32Array.from(a,(_,i)=>i), lo=root.slice(),hi=root.slice();
 const f=i=>root[i]===i?i:(root[i]=f(root[i]));
 let bestW=0,bestG=1,winners=[];
 for(const [g,i] of Q){
   let x=f(i),y=f(i+1);root[y]=x;
   lo[x]=Math.min(lo[x],lo[y]);hi[x]=Math.max(hi[x],hi[y]);
   let W=a[hi[x]]-a[lo[x]];
   if(W*bestG>bestW*g){winners=[];bestW=W;bestG=g;}
   if(W*bestG===bestW*g)winners.push({g,W,lo:a[lo[x]],hi:a[hi[x]],count:hi[x]-lo[x]+1});
 }
 return {winners,out:a.length,lo:a[0],hi:a.at(-1)};
}

const cases=[
 [7,91,1629,false,12,822,5164,5986,331,404],
 [8,124,2730,true,9,963,11219,12182,416,653],
 [6,185,7759,true,32,6168,59347,65515,605,864],
 [7,171,6287,true,12,4979,42857,47836,1343,2064],
 [8,151,4305,true,6,2942,22899,25841,1296,1876]
];
for(const [k,S,Q,D,g,W,lo,hi,count,size] of cases){
 const a=fiber(k,S,Q,D),b=optimize(a.a);
 if(b.out!==size||JSON.stringify(b.winners)!==JSON.stringify([{g,W,lo,hi,count}]))
  throw Error(JSON.stringify([k,S,Q,b]));
 if(k===6&&a.rows!==1139)throw Error("six-slot census");
 console.log(k,S,Q,b.winners[0],a.rows);
}
```
