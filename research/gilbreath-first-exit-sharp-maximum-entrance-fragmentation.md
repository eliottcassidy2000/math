# Sharp entrance fragmentation for supplied Gilbreath drivers

The [variable-entrance transfer](https://github.com/eliottcassidy2000/math/blob/7e1011998b181fd6e525dcac1e6cb2f6927fa073/research/gilbreath-integer-first-exit-transfer-fragmented-entrances.md) exhibits M/4+1 separate live intervals when the safe odd wall heights are 1,3,…,2M−1. The exact maximum over all finite even-driver blocks is **ceil(M/3)**, for every M≥1. For M≥3 a logarithmic-length block realizes the precise live pattern 100100100…, truncated to length M. The statement concerns supplied gaps and first exit, not the prime-2 wall.

## Upper bound: an isolated interior failure cannot occur

Reindex height a=2x+1 with 0≤x<M. Driver b=2d gives the map
```
f_d(x) = x−d       (x≥d)
       = d−x−1     (x<d).
```
Extend any live mask by zero on all nonnegative sites x≥M. Reading three consecutive input sites under f_d either traverses three consecutive image sites in increasing or decreasing order, or repeats two neighboring image sites at the half-integral fold. Thus the pattern 101 cannot be created by one backward safety step if the older mask had none: reversal preserves this pattern and adjacent equal outputs cannot form it. Extending the preimage by zero outside the input domain cannot create it either. The empty block starts with all M bits live, so induction excludes 101 for every block. Two distinct live components must have at least two zero sites between them. Consequently c components use at least 3c−2 sites, giving c≤ceil(M/3).

## Attainment: a ternary residue mask from binary folds

Write drivers in d-units (double each to get the physical driver). First build the singleton live mask {1}, by executing d=M+1 followed by d=2M−1. The first checks x≥1 and sends it to M−x; the second survives iff that image is M−1. Both may cause exits.

The singleton is precisely residue 1 mod 3 restricted to [0,3). Prepend folds successively at d=3,6,12,… while d<M. If the current live mask is residue 1 mod 3 on [0,d) and zero elsewhere, then the backward preimage at d has this same residue on [0,2d), clipped to the domain: below d it uses d−x−1, above d it uses x−d, and 3 divides d. Stop when this covers the domain. For M=3 no such folds are needed. Finally prepend d=2, which converts the full-domain residue 1 mask to residue 0. This attains the upper bound with all physical drivers at most 2(2M−1). For M=1,2 the empty block attains one component.

Example M=16: the physical drivers (4,24,12,6,34,62) leave exactly the six singleton heights 1,7,13,19,25,31. The two final gates are allowed to reject at different addresses; the earlier construction showed a weaker lower bound under the additional same-address requirement. The Pascal realization and odd-wheel dilation of the cited note apply here as well, yielding admissible finite integer templates without claiming consecutive primes.

```js
for(let M=3;M<=1024;M++){
 const d=[];for(let x=3;x<M;x*=2)d.push(x);
 const w=[2,...d.reverse(),M+1,2*M-1];
 for(let i=0;i<M;i++){
  let x=i;for(const t of w){x=x>=t?x-t:t-x-1;if(x>=M)break;}
  if((x<M)!==(i%3===0))throw Error("ternary mask");
 }
}
```
