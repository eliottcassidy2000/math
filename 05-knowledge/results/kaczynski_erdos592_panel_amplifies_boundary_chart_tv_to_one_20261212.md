# One Darby boundary fan plus common probes makes the canonical chart laws disjoint in the limit

2026-12-12. [Euler's two-fan construction](https://github.com/eliottcassidy2000/math/commit/7578ae89ff46c92a082840e0880582b6930898e2) reaches total variation 40/43 using only the empirical rates of two split boundary fans. The same arrow-preserving, actual-host construction reaches **total variation tending to 1**, already with one split fan, by keeping a common panel of interior spokes. The panel conditions on what the average fan rate discarded. This is incompatibility of the specifically prescribed canonical joint laws, not a capacity drop or an answer to #592.

## Actual nested charts

Take local labels 1 followed by R row indices j and T later probe indices k. For all local labels other than 1 choose physical labels alpha_i in increasing order. For each i>1 choose a distinct a_i below all alpha. Use the map
```
(i,j) -> (alpha_i,alpha_j)      for 1<i<j,
(1,j) -> (a_j,alpha_j).
```
Because only alpha labels can act as a matched head and tail, this is induced and preserves every forward shift arrow. The [actual Darby forward-link lift](https://github.com/eliottcassidy2000/math/commit/79cf82f3a0a3286914ecde7bdc85496041e44c84) puts the whole physical shift graph in a single actual apex link. Both charts therefore have the same physical spokes for the following reads: the R fan bits O_(1,j) and the RT panel bits O_(j,k), using the above map for the inner chart. Each bit is omission rather than retention. In either chart apply the canonical ordered iid q-tag law, with global q=3,4 of respective probabilities 27/43 and 16/43.

## Witness event

Accept if two rows have identical entire panel strings but differing fan bits.

In the inner chart, if the probe bank contains all q tags, equality of the panel rows forces equality of the row tags. Their fan bits use the same tag at 1 and must then also agree. Failure to see some tag among the T independent probes has probability at most q(1-1/q)^T<=4(3/4)^T.

In the outer chart the R pairs of tags (at a_j,alpha_j) are disjoint, hence independent conditional on q. A row with tag 2 and low tag 1 has fan bit one; a row with tag 2 and low tag at least 2 has bit zero. Both types have the same panel string whatever the probe tags are. Their probabilities per row are 1/q²>=1/16 and (q-1)/q²>=3/16. Thus with probability at least 1-(15/16)^R-(13/16)^R, both types occur. By comparing the same physical event in the two charts,
```
TV >= 1 - (15/16)^R - (13/16)^R - 4(3/4)^T.
```
In particular R=T -> infinity gives TV -> 1, the maximum possible. Under any simultaneous selector at least one marked-spoke law is at TV distance at least half the displayed lower bound from its prescribed canonical marginal. The outer law can still have optimal *individual edge probabilities* on the inner chart, just as in Euler's construction.

## Exact small replay

At R=2,T=1 enumerate tags for the two row labels, one probe, and the one or two low labels. For q=3,4 the event counts are (12 of 81,40 of 256) in the common-low chart and (68 of 243,296 of 1024) in the split chart. The finite example is not disjoint; missing probe tags give a real false-positive channel.
```js
function run(q,split){
  const x=Array(split?5:4);
  let hit=0,total=0;
  function put(i){
    if(i<x.length){
      for(let a=1;a<=q;a++){x[i]=a;put(i+1);}
      return;
    }
    let [j1,j2,k,a,b]=x;
    b??=a;
    hit+=Number((j1<k)===(j2<k) && (a<j1)!==(b<j2));
    total++;
  }
  put(0);return [hit,total];
}
for(const q of [3,4])console.log(q,run(q,false),run(q,true));
```
The receipt tests equality after conditioning on the panel, not an unrelated two-point marginal. A purely rate-based compression drops exactly the common row-tag information that distinguishes the laws.
