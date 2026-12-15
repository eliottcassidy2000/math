# Exactly when one more right-edge fold increases the prospective parity cap

[Cauchy's backward-component cap](https://github.com/eliottcassidy2000/each-problem/blob/17bd339588a132afc2c3852a4b3a9f8e2dfcaeda/gilbreath/predictive-right-edge-parity-cap.md) gives the largest candidate interval that already merges with the 0 or 1 half-gap representative. Here is a one-step criterion for whether that prospective cap changes, an unbounded jump example with a unit fold, and a census of the actual jump locations. No next-prime information is used to compute a cap or a jump.

## One marked obstruction tells whether the cap will grow

Let F be the known fold prefix. Write [u,u+1] for the images of 0 and 1 in increasing order, and K for the largest integer with F([0,K])⊆[u,u+1]. Track the nearest excluded input K+1, and put b=F(K+1). Every absolute fold preserves integer adjacency (opposite parity and distance at most one). Therefore b is either u−1 or u+2. In the lower case F(K)=u, and in the upper case F(K)=u+1.

A further center a increases K **if and only if**
```
a=u      when b=u−1;
a=u+1    when b=u+2.
```
Proof: previous successes cannot be lost. The next input K+1 was already mapped beyond the old pair; its parity representative in that pair is the *opposite* endpoint from F(K). Two distinct values have the same absolute distance from a exactly when a is their midpoint. In the two cases it is as displayed, and the newly folded pair is {0,1}. Until this pivot appears, just update the three tracked values F(0), F(1), F(K+1). At the pivot, compute the new K by the existing backward-component recursion, then re-seed the first excluded input. Equivalently before the pivot the target interval is enlarged by exactly the marked outer neighbor: from [u,u+1] to [u−1,u+1] or [u,u+2]. Not every gap outside the contiguous cap fails; this gate is for the *first outside input* only. Parity reduction is not an assertion that either class has apex one.

A fold of size one can have an arbitrarily large jump. For M≥2, take M−1 copies of center 2. On [0,2M] these fold onto [0,2], with F(1)=1 and with F(0),F(2) the two opposite even endpoints. Hence the initial cap is exactly 1. One more fold at center 1 merges both even endpoints, giving cap exactly 2M: the input 2M+1 comes through the earlier folds as 3 and then goes to 2. This is a synthetic example; the finite jump bound cannot depend on the last center alone.

## Genuine bounded replay

Using the exact maintained right edge through 2,000,000 and the first 64 folds at every prefix with n≥66, the incremental gate found 4,202,071 jumps in 148,868 prefixes (one of them is the terminal prime and has no next prime in the sieve). Every final cap matched the independent two-pass component rule. In the 148,867 next-gap comparisons, 148,838 actual next gaps lay within the cap, matching Cauchy's count. The lower-endpoint gate fired 270,858 times and the upper-endpoint gate 3,931,213 times. The largest single increase was **1,341 half-gap units**, at p=927,961, on fold 63: center 1 raised the cap from 25 to 1,366. One more fold moves that same prefix's depth-64 cap to 1,367. The first real out-of-cap next gap remains 43 against a cap of 42 at 338,033, as Cauchy reports. This records the predictive cap's dynamics, not a new primality or apex theorem.

### Reproduction in compact form

Sieve and form the first 64 centers as in the linked census. For every endpoint initialize K=1, pair=(0,1), outside=2. For each a in order:
1. Sort the current pair to obtain u and u+1. Require outside=u−1 or outside=u+2 and set pivot to u or u+1 respectively.
2. Apply the fold to the two ordered reference values and the old outside value; keep the new image of 0 in a depth-indexed array.
3. If a=pivot, use the Cauchy backward rule on the prefix so far to get Knew, check Knew>K, and apply that prefix to Knew+1 to get outside. Otherwise keep K and take the folded outside.
4. Compare the cap after 64 folds to the same backward rule run independently at depth 64.

The uniform future obstacle is now specific: until a known fold hits the identified pivot, simply deepening this exact prefix cannot certify even its nearest excluded half-gap. This does not show that the actual next gap equals that outside input or whether it later reaches apex one.
