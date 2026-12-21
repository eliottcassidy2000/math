# The six-symbol mod-3 exit fiber is also exactly 3·2^(n−4)

The [five-symbol mod-3 sharp theorem](https://github.com/eliottcassidy2000/math/blob/4e00c7e1adc90f42eb9449e5b6762173d48909f5/research/shannon-gilbreath-five-symbol-wheel3-global-sharp-fiber.md) extends unchanged to gaps {1,...,6} (same fixed starting nonzero residue). For n≥4 the largest span-pinned complete-exit fiber is exactly 3·2^(n−4); n=1,2,3 give 1,1,2. This is a new upper bound despite the extra even gap 6 (a hold), not just the lower construction in the smaller alphabet.

Write m=n−1. The first gap fixes the starting state for the tail, and T fixes every positional parity. At any remaining site, the wheel allows precisely two values of that parity: one hold and one switch. For any prescribed prefix of tail choices, the pinned total fixes the ending residue, hence the parity of the remaining switches. If there is at least one further site, exactly half the binary suffix-choice words end at that residue. Thus each fixed first-two choice can contribute at most 2^(m−3) tapes with the specified total at m≥3.

If the first two tail choices do not all yield the same first two exits, there are at most three surviving choices and the desired bound follows. Enumerate the four legal paths for each fixed first gap, residue, and two positional parities. There are only two cases where all four give the same two exits:

```
first gap; residue after it; tail parities; common exits; legal pairs
4; 1; even,odd; 2,1; (2,1),(2,3),(6,3),(6,5)
5; 2; even,even; 1,1; (4,2),(4,6),(6,4),(6,6)
```
In the first case the pair sums are 3,5,9,11; in the second 6,10,10,12. In both, there is a pair of distinct prefixes with the same ending residue (same pair sum mod3) but different pair sums. Such two prefixes cannot both reach the pinned span using the same suffix-choice word: they start that suffix at the same residue, so their actual future gap sequence is identical. And exactly half those suffix-choice words have the correct terminal residue. Thus these two prefixes jointly contribute at most 2^(m−3) tape words, rather than twice that. The other two prefixes each contribute at most the same quantity. Again maximum 3·2^(m−3).

The five-symbol aligned midpoint family attains the upper bound. For n3, the first gap fixed and first tail exit give at most two possible second gaps; the pinned sum fixes the third, so at most two, attained by (2,1,3) and (2,3,1) with the aligned residue. Shorter lengths injective with pinned span.

## Verify the finite exceptional pair list
```js
let q=6,bad=[];
for(let a=1;a<=q;a++)for(let s=1;s<=2;s++){let r=(s+2*a)%3;if(!r)continue;for(let p1=0;p1<2;p1++)for(let p2=0;p2<2;p2++){let M=new Map();for(let x=1;x<=q;x++)if((x&1)===p1&&(r+2*x)%3){let r2=(r+2*x)%3;for(let y=1;y<=q;y++)if((y&1)===p2&&(r2+2*y)%3){let c1=Math.abs(x-a),c2=Math.abs(Math.abs(y-x)-c1),key=c1+","+c2;M.set(key,(M.get(key)||[]).concat([[x,y]]));}}for(let [k,z] of M)if(z.length===4)bad.push({a,s,r,p1,p2,k,z});}}
if(bad.length!==2||bad.some(o=>!o.z.some((a,i)=>o.z.some((b,j)=>i!==j&&(a[0]+a[1]-b[0]-b[1])%3===0&&a[0]+a[1]!==b[0]+b[1]))))throw Error("exception");
```

This is a wheel-admissible fiber theorem, not a prime adjacency proof. The key graph structure is two state vertices, with legal hold/switch edges; equal ending state is an exact gluing criterion, while distinct accumulated spans prevent the two lifts being simultaneously accepted.

Sign convention note for the five-symbol proof: an even switch deviates from baseline3 by the negative of the odd switch's sign (odd switch is ±2, even ∓1). The distinct final-parity argument there is unchanged, since the two possible total deviations still differ by2.
