# All 31 ternary carrier words at the same literal unit scale
The last variable-scale witness in [the full 31-word actual bank](https://github.com/eliottcassidy2000/math/blob/07a04b4becdac2ac13621e52c39e686ed5420fae/research/shannon-gilbreath-actual-full-31-ternary-carrier-words.md) is now replaced by a genuine c=1 witness. A segmented sieve found six consecutive primes
1441274839, 1441274869, 1441274899, 1441274929, 1441274959, 1441274987.
Their half-gaps are 15,15,15,15,14, so M=15, c=1, with binary transitions (0,0,0,0,1) and literal row-two label 0001. Exact trial division checks every integer in the interval. Together the 31 words now use uniformly c=1 (M remains independently chosen per block), i.e. actual literal heights 0,1,2 in half-gap units. The last endpoint is 1,441,274,987. Independent trial division on the replacement bank checked 1,237 integer sites.

Use the same verifier from the predecessor note, replacing the B entry for 0001 by
```js
["0001",[1441274839,15,1,[15,15,15,15,14],1441274987]]
```
and the final printed number of checked sites by 1237.
No minimal-root assertion, no conditioning on Dickson, no simultaneous additive placement, no leading-wall implication. This completes every four-cell integer row-two word permitted by the two-shore language.
