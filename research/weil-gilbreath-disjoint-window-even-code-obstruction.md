# A disjoint-window obstruction to six one-lie reads

The [Pascal rise-clock definition](https://github.com/eliottcassidy2000/math/blob/1bdb970b9cbaf85efab0e28b739fdbb504a5e925/research/gilbreath-pascal-rise-clock-sharp-parity-witnesses.md) is d=P x with zero-based P[i,j]=1 if j is a binary submask of i. Thus the raw data are x=P d since P²=I. A raw query q pulls back to Pᵀq. One answer may be wrong. Take k≥3 marked ones and distinguish the reference from every word of weight below k.

## General obstruction

Partition (or restrict) the raw sites into disjoint regions; each query lies entirely in one region. Suppose (i) every region has rank below k on the marked toggle directions and (ii) some marked singleton functional is not expressible by a query within any one region. Then **k+2 adaptive queries cannot suffice**, even with rereads.

On the honest branch the first k+1 queries must separate all bad words by distance at least two. Otherwise a bad word can match the prefix at a cost of at most one lie and then give its truthful last response, which the reference must accept as a possible lie. If the strategy stops earlier on honest answers it must already separate by distance two, so extend its prefix to k+1 with arbitrary legal forms for this argument. Pure deletions force these k+1 forms to induce the even-weight code on marked displacements: the map is injective and its image is a hyperplane containing none of the unit words. In particular the only nonzero row relation on the marked restriction uses every row.

For every unmarked toggle coordinate let b be its column in this bank. If some b is odd, each of the k+1 even words b+e_j decodes on the marked space to a deletion of size at most one. Otherwise that deletion with one outsider on is bad, and it has the forbidden truth difference e_j. These k+1 deletions are distinct, hence include zero, forcing b=e_a for one a. The other k words e_a+e_j decode to the k singleton deletions. Thus the bank includes all k marked singleton functionals, contradicting (ii). This uses only the odd-outsider part of [Littlewood's delayed-read classification](https://github.com/eliottcassidy2000/math/blob/bfbcbe5a310868bfe73d0546eb1a1cace10d72b0/research/littlewood-gilbreath-delayed-pooled-feedback-locality.md), not any assumption about fixed queries off the honest branch.

If every outsider column is even, the sum of all k+1 physical query masks vanishes: it does so on all toggle coordinates, and the toggle-to-raw map is invertible. Disjoint raw supports imply that the masks in each queried region separately sum to zero. The unique relation on the marked restriction then requires all k+1 masks to be in one region, contradicting (i).

## Original twelve-toggle plateau

Here the named toggle coordinates are (2,3,4,12). The singleton raw probes at positions 1–4 have restricted rows (0,a,b,a+b+c); probes at 9–12 have rows (0,a,b,a+b+c+d). The left window misses d completely and in the right window c and d always have equal coefficients. Thus both have rank 3, and singleton d is absent from both local spans. The bound is seven, sharp by [Hardy's tree](https://github.com/eliottcassidy2000/math/blob/3424991074b53675fde10601870b970cdd90756c/research/hardy-gilbreath-pascal-two-window-seven-pooled.md).

## An orientation check

The [pair-only construction for the transposed convention](https://github.com/eliottcassidy2000/math/blob/fc123afd0dac7d8572063288c90da834c801469c/research/nemenyi-gilbreath-six-raw-pair-feedback.md) has opening raw masks [1,2048,10,2056,3]. On the original clock the all-zero toggle word gives truth differences 00011 on those masks. If report four is flipped, only report five disagrees, so the tree requests its fifth-branch mask 12. That mask gives a matching answer and the bad word passes. The original and transposed replays are thus different observation problems.

```js
function P(x) {
 let y=0;
 for(let i=0;i<12;i++)
  for(let j=i;;j=(j-1)&i){y^=(x>>j&1)<<i;if(!j)break;}
 return y;
}
const wt=x=>x?1+wt(x&(x-1)):0;
const delta=P(2062);
if(delta!==1774)throw Error(delta);
const ask=q=>wt(q&delta)&1;
if([1,2048,10,2056,3].map(ask).join("")!=="00011"||ask(12)) throw Error("orientation");
```

This is a finite parity-observation theorem, not a new claim about actual consecutive-prime tapes.
