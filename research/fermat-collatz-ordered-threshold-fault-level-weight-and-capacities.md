# Weighted information bound for alternating threshold labels, with exact capacities

The [literal narrow Collatz rails](https://github.com/eliottcassidy2000/abstract-structures/blob/c31bc8eef4fe804414de87fed9c5663a17f4f95d/concepts/cut-codes/collatz-consecutive-rails-logarithmic-once-only-location.md) have alternating classes on increasing candidate orders. The [21-scale separation](https://github.com/eliottcassidy2000/math/blob/eeae43a5b1489cb0b16d57149970b6c7e4d03358/research/collatz-consecutive-rails-exact-threshold-budgets-class-versus-board.md) shows the class can cost one read less than full location. This note gives an all-lie-budget lower bound and independently extends the [three-run exact table](https://github.com/eliottcassidy2000/math/blob/1aaf657b36b3a79f18c81df78fd93ed8ba4eac71/research/collatz-threshold-parity-first-gap-and-three-copy-logarithmic-crop.md).

## A transcript with minimum j lies is worth no more than j+1 candidates

For a fixed transcript, let D(x) be the number of recorded threshold replies inconsistent with candidate x. Fix a surviving candidate minimizing D, with D(x₀)=j. As x moves strictly to one side of x₀, an individual reply changes its disagreement indicator at most once. Any downward change is the correction of one of the j original disagreements. Each of those corrections can occur on only one of the two rays. Starting in the component containing x₀, each additional component of {x:D(x)≤e} requires at least one downward change after an intervening gap. Hence there are at most **j+1** live intervals. At a classifying leaf each live interval consists of a single board because adjacent boards have opposite labels. The bound is sharp: query the consecutive 2e cuts in order, reporting left at alternate cuts starting with the first and right at the others. The discrepancy on the 2e+1 ordered candidates alternates e and e+1, so a single class leaf retains e+1 separate candidates.

Charge a candidate-transcript occurrence that used i lies a weight 1/(i+1). At each leaf, if the minimum i is j, there are at most j+1 such occurrences and their individual weight is at most 1/(j+1). The total leaf charge is therefore at most one. For any deterministic tree of depth q padded to exactly q replies, one candidate produces distinct transcripts for each choice of lie positions. Thus a necessary condition for classifying N alternating candidates with e adversarial bit flips is

    2^q ≥ N Σ_(i=0)^min(e,q) binom(q,i)/(i+1).

For one lie this is the known 2^q ≥ N(q+2)/2. For two lies it gives 2^q ≥ N(q²+2q+6)/6. This counts a transcript reachable with one lie differently from a transcript that can only be reached with two, rather than giving every ambiguous leaf capacity e+1. It is a lower bound, not asserted to attain the exact optimum. Physical subsets of thresholds can only make the task harder.

## Exact one-lie capacities through depth 14

| Reads | Full board | Class only |
|---:|---:|---:|
| 8 | 22 | 22 |
| 9 | 40 | 42 |
| 10 | 76 | 78 |
| 11 | 142 | 146 |
| 12 | 268 | 272 |
| 13 | 500 | 510 |
| 14 | 944 | 962 |

These are numbers of boards, not merger scales (each scale has two boards). At fourteen reads, the difference is nine entire scales. Any parity policy is within one additional read of full location, since at an ambiguous monochromatic leaf both possible candidates have already spent the lie and a fresh separating threshold locates them.

The compact recursion stores (l,a,r), the lengths of the honest interval and its two adjacent one-lie extensions. Reflection permits l≤r. For a cut s places into the honest interval the two next states are (l,s,a−s) and (s,a−s,r). A cut j places into the left extension has one continuation (l−j,a,r); the other has no honest candidate and two remaining blocks of lengths j and a separated by l−j omitted candidates. With the lie spent, full location needs the binary-search budget for j+a points, and the class needs the budget for j+a−1 runs if the gap length is odd, otherwise j+a. The right extension is symmetric. While an honest interval remains the union is contiguous; even an adversary using no future lies requires one terminal leaf per remaining board. The replay uses this and the leaf-weight bound for pruning. Monotonic restriction to a consecutive initial subbank validates binary search for the maximum N.

The [three-copy cache](https://github.com/eliottcassidy2000/math/blob/1a8e901fd655b2e12a32cbbb1c161fad009aeb3f/research/collatz-consecutive-rail-exact-one-lie-threshold-budgets.md#exactly-three-physical-copies-per-cut-suffice) transfers one-lie policies to the constructed literal rails without a reread. This proves no claim about a generic crop or Collatz descent.

```js
function table(Q){
 const all=[];
 for(const C of [false,true]){
 const M=Array.from({length:Q+1},()=>new Map()),cap=[];
 function g(l,a,r,q){
  if(!a)return l+r<=2**q;
  if(l>r)[l,r]=[r,l];const n=l+a+r;
  if(n<=1)return true;
  if(q===0||n>2**q||(cap[q]!==undefined&&a>cap[q])||(q+(C?2:1))*a+l+r>2**(q+(C?1:0)))return false;
  const H=M[q],K=(l*131072+a)*131072+r;if(H.has(K))return H.get(K);
  const h=2**(q-1),p=C?2*h:h, d=q+(C?1:0);
  
  // h child cap n'=l+a or a+r for inner splits, independent of s! (see direct test below)
  if(l+a<=h&&a+r<=h){
   const A=Math.max(0,Math.ceil((d*a+r-p)/(d-1)),a-cap[q-1]),B=Math.min(a,Math.floor((p-l-a)/(d-1)),cap[q-1]);
   const center=Math.max(A,Math.min(B,Math.round((a+(r-l)/(d-1))/2)));
   for(let j=0;j<=Math.max(center-A,B-center);j++)for(const s of j===0?[center]:[center-j,center+j]){
    if(s<A||s>B||s===0&&l===0||s===a&&r===0)continue;
    if(g(l,s,a-s,q-1)&&g(s,a-s,r,q-1)){H.set(K,true);return true;}
   }
  }
  for(let j=Math.min(l-1,h-a+(C?1:0));j>0;j--)if(j+a-(C&&(l-j)%2?1:0)<=h&&g(l-j,a,r,q-1)){H.set(K,true);return true;}
  for(let j=Math.min(r-1,h-a+(C?1:0));j>0;j--)if(j+a-(C&&(r-j)%2?1:0)<=h&&g(l,a,r-j,q-1)){H.set(K,true);return true;}
  H.set(K,false);return false;
 }
 let top=1;
 for(let q=0;q<=Q;q++){
  let L=top,H=Math.min(2**q,Math.floor(C?2**(q+1)/(q+2):2**q/(q+1)));
  while(L<H){const b=(L+H+1)>>1;if(g(0,b,0,q))L=b;else H=b-1;}
  cap.push(L);top=L;
 }
 all.push(cap);
 }
 return all;
}
const out=table(14);
if(out[0].join()!=="1,1,1,2,2,4,7,12,22,40,76,142,268,500,944"||
 out[1].join()!=="1,1,1,2,2,4,7,12,22,42,78,146,272,510,962")throw Error("capacity");
console.log(out);
```

## The 1,024-scale separation closes again

The 14-read class capacity rules out a 15-read parity decoder on 2,048 boards without searching the 15-read state space. After the first threshold at least one truthful branch contains at least 1,024 consecutive untouched boards, and all of them still have their lie available. Yet 14 further tests can classify at most 962 boards even without any spent-lie flanks. Equivalently the 15-read capacity is at most 2·962=1924. The [16-read full-location tree](https://github.com/eliottcassidy2000/math/blob/7c0d1c13a9afd23c36bc0b6f0892d91e056dd739/research/collatz-consecutive-rails-1024-exact-sixteen-full-location.md) gives a class upper bound of 16 as well. Thus the class and full board cost **exactly 16 at 1,024 scales**, even though they separate at smaller banks.
