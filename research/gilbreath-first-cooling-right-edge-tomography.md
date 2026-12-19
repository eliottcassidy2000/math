# The right edge of each first-cooling response determines the integer front

This extends [Hardy's one-site alias](https://github.com/eliottcassidy2000/math/blob/d532a3906adbe6b6664485d30ebca8f353c6f126/research/hardy-gilbreath-one-site-mod4-cooling-alias.md) in the other direction: even with only one bit of allowed entrance parity, all hypothetical append responses plus the old parity row determine the entire old integer front.

Let x[0],...,x[n-1] be a nonnegative integer front, y[0]=h a positive half-gap, and y[k+1]=|y[k]-x[k]|. Write C(h) for the first index k with x[k]>=2 and y[k+1]<=1, or no index if none. Put S[k]=sum(x[0..k]). At every hot k (x[k]>=2):

* C(S[k])=C(S[k]+1)=k. Both probes stay on the subtraction branch through k: after every earlier subtraction the remainder is at least x[k]>=2.
* C(h) cannot equal k at h>S[k]+1: all steps through k still subtract and leave at least 2.
* Consequently, for each prescribed parity e, the rightmost positive h of that parity with C(h)=k is S[k]+1-((S[k]+1-e) mod 2), with residue chosen in {0,1}. This holds even if earlier hot positions have disconnected response sets.

The labels that appear in the restricted response are exactly the hot sites. The old parity prefix through k already tells S[k] mod 2; thus its right edge determines S[k] exactly. Recover every hot height by subtracting the previous hot prefix sum (zero if none), and subtracting the sum of intervening cold cells, which are exactly their bits in the parity row. All remaining cells are cold and given by their bits. Conversely the parity row and these right edges suffice to generate every response. No assumption about the generation of the front is needed.

A single separating probe exists for any two proposed fronts with the same parity row. Take the first differing site k. Pick the larger of the two heights there (it is hot) and use the right-edge probe for that front, of whichever entrance parity is allowed. If the smaller height is cold, that front cannot name k; otherwise the heights differ by at least two and the probe is past its right edge. The complete parity row alone may be identical, but the integer front is not a redundant refinement if all possible next probes must be answered. This is an identifiability result, not an efficient arbitrary-front reconstruction from a realistic number of probes. Testing h<=nH+1 is sufficient if there is a proven cap H.

## The actual 2341 append and the missing branch

At 2339 Hardy's two omission fronts differ at old depth 2 with 2 versus 6, after a common prefix 3,8. The right edges for depth 2 are 14 and 18, respectively (odd-restricted right edges 13 and 17). The common genuine next half-gap is instead 1; it has first responses 5 and 2. This separates the arithmetic branch where the actual gap lies from the far-right branch that makes inversion simple. For example, hypothetical h=13 swaps the labels to 2 and 5. One cannot act as though h=13 or 17 is selectable on the unedited prime tape.

This combines [staircase address versus survival](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md), [cap-three dyadic delay](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-cap-three-single-contact-dyadic-delay.md), and [actual-prime tags versus a moving comparison bank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-prime-tags-and-all-subset-obstruction.md). The right edge is an exact interval address in *entrance-height* space; local caps, subsequent retirement, and actual consecutive-prime accessibility are different issues. In particular this does not prove Gilbreath.

## Finite replay of the endpoint formula

All 19,531 rows of lengths 0 through 6 and heights 0 through 4 were tested, with 468,751 theoretical probes in total.

```js
function first(row,h) {
  for(let k=0;k<row.length;k++){
    h=Math.abs(h-row[k]);
    if(row[k]>=2&&h<=1)return k;
  }
  return -1;
}
for(let n=0;n<=6;n++) for(let t=0;t<5**n;t++){
  const x=Array.from({length:n},(_,k)=>Math.floor(t/5**k)%5);
  const edge=[new Map(),new Map()];
  for(let h=1;h<=4*n+1;h++) edge[h%2].set(first(x,h),h);
  let s=0;
  for(let k=0;k<n;k++){
    s+=x[k];
    for(let e=0;e<2;e++){
      const expected=x[k]>=2?s+1-((s+1-e)%2):undefined;
      if(edge[e].get(k)!==expected)throw Error([x,k,e]);
    }
  }
}
```
