# A meet-closed near-optimal read is a chain if it survives an erasure

In the calibrated Rule 90 parity certificate on the prime prefix ending at 84,047, the [single-erasure lower bound](https://github.com/eliottcassidy2000/math/blob/49c7083cbbfe0a097c53aea5acb14fd61ac23645/research/fermat_pascal_optimal_lane_fibers_and_single_erasure_20261214.md) is 37 lanes to retain 35 payments. A [56-lane protected witness](https://github.com/eliottcassidy2000/math/blob/006be071391ceb27421e0d01dfbda5f281df0b54/research/gilbreath_pascal_single_erasure_56_lanes_and_43_extension_barrier_20261214.md) is meet-closed, as was the old unprotected optimum. This pattern cannot continue down to 37 lanes: **on a Boolean address cube of dimension m, a meet-closed k-lane set with k≥7 certifies k−2 outputs after any single erasure if and only if it is a chain and all its bucket parities are odd.** In particular it has k≤m+1. For the 512 lanes (m=9), any meet-closed witness protecting 35 payments needs **at least 38 lanes**, independent of the actual prime input. Non-meet-closed 37-lane witnesses are not excluded.

## Column loss translates into a cover constraint

Order the observed lanes Q by bitwise inclusion, and let z be the disjoint bucket parity vector. Each nonempty Pascal column has a least observed container because Q is meet-closed. Hence the minimum output weight equals the number w of lit buckets (entries 1 in z). Erase a read at q. The only alternatives for the bucket vector are z and z plus the mod-2 inverse-zeta column at q. Write S(q) for that column's support. (For the incidence algebra conventions see [Rota's original paper on Möbius functions](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/rota1.pdf).) The required inequalities are
```
w >= k-2;    |S(q) ∩ lit| − |S(q) ∩ dark| <= w−k+2    for every q.
```
The support S(q) contains q and every upper cover of q. If q has exactly one upper cover, then S(q) consists of those two vertices: all further elements above q have Möbius coefficient zero, by the incidence recursion. Meet closure supplies a common least element.

- **No dark buckets.** Every q has at most one upper cover, since |S(q)|≤2. Starting at the least element this forces the whole set to be a chain. Conversely a fully lit chain loses at most two under a single erasure.
- **One dark bucket a.** Any nonmaximal lit q must have a in S(q). If a is not a cover, the budget permits only one upper cover (q, a and that cover already total three), which makes a's coefficient zero. Thus every nonmaximal lit q is covered by a and has at most one other cover. There is at most one lit vertex below a: two lower covers of a would have a meet strictly below them, which cannot itself be covered by a. The dark a has at most two upper covers and each is maximal (a nonmaximal lit vertex would have to be below a). If an additional maximum is not above a, its meet with a must be the optional sole vertex below a. It covers that vertex, since an intervening lit vertex would be nonmaximal and therefore below a. There is room for at most one such extra maximum. This gives k≤5.
- **Two dark buckets a,b.** Every lit q has a dark upper cover. For otherwise: no covers is already a failure; one cover forces all more distant coefficients zero; two or more lit covers would make at least three lit entries in S(q), exceeding the two available dark ones. No vertex's column can contain more than two lit entries. If a,b are incomparable, both are maximal. Suppose a has two distinct lit lower covers x,y. Their meet t₀ is lit, and must be covered by b. It must equal t=a∧b, since t₀≤t<b. Also x,y cover t: any intervening lit vertex below x or y would have to be covered by b, so would be at most t. This gives three lit entries t,x,y in S(t), a contradiction. Thus each dark bucket has at most one lit lower cover and k≤4.
  
  If a<b, at most one lit vertex c lies strictly below a. Such vertices must be covered by a, and the meet of two would be a lit vertex below a not covered by it. Every lit vertex above a is covered by b and covers a, because an intervening lit vertex could be covered by neither dark vertex; there are at most two by the column at a. A lit vertex incomparable with a has meet c with a, so can exist only when c exists. It covers c: an intermediate lit vertex below it cannot be covered by b, and one below a would contradict uniqueness of c. There is at most one such incomparable vertex, since S(c) includes c itself and can include at most two lit entries in total. This gives k≤6.

The six-lane exception is real: Q=(0,1,2,5,9,15) with dark buckets 1 and 15 gives w=4 and a one-erasure floor of 4. The two dark elements are comparable, and the lit upper covers of 1 are 5 and 9. Thus the threshold k≥7 cannot be lowered without listing exceptions. This is a property of binary Pascal observation and a free completion model; it does not estimate the actual Gilbreath wall at untested prime cutoffs.

## Exact replay

All meet-closed sets of size at least three through four address bits, and all transcripts with at most two dark buckets, are checked by triangular inversion. Transcripts with more dark buckets already fail without erasing a read.

```js

function check(m){let closed=0,robust=0,all=0,cases=0,ex=[];
 const N=1<<m;
 for(let b=1;b<(1<<N);b++){
  let q=Array.from({length:N},(_,i)=>i).filter(i=>b>>i&1), k=q.length;
  if(k<3||!q.every(x=>q.every(y=>b>>(x&y)&1)))continue;closed++;
  const C=q.map((x,j)=>{let u=1<<j,s=0;for(let i=0;i<k;i++)if(u>>i&1){s|=1<<i;for(let t=i+1;t<k;t++)if((q[t]&q[i])===q[i])u^=1<<t;}return s;});
  const mask=(1<<k)-1,pc=x=>{let z=0;while(x){x&=x-1;z++}return z;};
  const zs=[mask,...q.map((_,i)=>mask^(1<<i))];for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)zs.push(mask^(1<<i)^(1<<j));
  for(const z of zs){cases++;let w=pc(z), r=Math.min(w,...C.map(c=>pc(c^z))), chain=q.every((x,i)=>i===0||(x&q[i-1])===q[i-1]);
    if(r<k-2)continue;robust++;
    if(w===k)all++;
    if(k>=7 && (!chain||w!==k))throw Error("classification");
    if((w===k-1&&k>5)||(w===k-2&&k>6))throw Error("small exception bound");
    if(w<k&&k>=5&&ex.length<10)ex.push({q,z,k,w,r});
  }
 }
 return {closed,robust,all,cases,ex};
}
const result=check(4);if(result.closed!==4878||result.cases!==173200||result.robust!==1455)throw Error('replay');
console.log(result);

```
