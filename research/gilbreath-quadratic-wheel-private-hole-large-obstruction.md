# Quadratic-residue wheels give minimal width-eight obstructions of about p/2 branches

The [unbounded-arity construction](https://github.com/eliottcassidy2000/math/blob/11dfe4b6aeced8ea35a555aa57e083c61494f49a/research/gilbreath-width8-shared-prefix-four-way-and-unbounded-wheel-helly.md) gives some minimal wheel obstruction of at least (p−17)/8 alternatives. The following explicit family gives nearly four times as many, using only full third blocks and keeping a **named private hole** for each branch.

Let p>44 be prime with p≡241 modulo 840, and let Q be the nonzero quadratic residues modulo p. The prefix consists of width-eight alternating/full blocks with source letters 1,5, common left marked offset zero, C=2p and K=p+1. Both physical constants are even, C≡K is a unit modulo 3, and C<3K makes the first seam an exact local first hit. Modulo p the filler is zero, K is one, and the prefix offsets relative to the end seam are
```
S={−44,−43,−42,−41,−40,−35,−30,−25,−20,−15,−10,−5,0}.
```
There is a minimal p-obstruction with exactly
```
(p−1)/2 − #{nonzero nonsquares in S}
```
alternative third blocks. The subtracted count lies between two and five. In particular at p=241 the exact construction has **116** full alternatives. For infinitely many p, the count is exactly (p−1)/2−2 (add p≡1 modulo 11,41,43, a compatible reduced progression, and use Dirichlet's theorem). These are explicit obstruction families, not a maximality assertion for arbitrary families.

## One private hole per square mark

The congruence on p makes −1,2,3,5 squares and 7 a nonsquare by quadratic reciprocity. Thus among multipliers 1,…,8 exactly one, namely 7, is a nonsquare. For each a∈Q with 7a∉S allow a full third block of mark residue a. It is realized by choosing the next source letter t≡a modulo p and t≡2 modulo 3; it can be taken arbitrarily large so the local depth-eight hit at the second seam is strict.

The eight noninitial offsets of that block are a,2a,…,8a. Its only nonsquare is 7a, and no other retained square mark supplies that nonsquare. Hence deleting that branch uncovers 7a. All nonsquares not already in S are supplied in this way. For every nonzero square y, there are seven possible square marks supplying it, y/u for u∈{1,2,3,4,5,6,8}. The prefix removes at most five marks, so at least two of those seven suppliers remain. The prefix already contains zero. This proves that the entire family fills the p wheel while every proper subfamily misses a residue.

Indeed S always has the nonsquares −42 and −35. The only other possible nonsquares in S are −44,−43,−41. Making 11,43,41 squares produces exactly the two permanent exceptions.

As before, all proper subfamilies can be made admissible on *all* wheels at once: multiply the physical C,K and all marks by the product of primes up to the total number of addresses, omitting 3 and p. At these two primes the marked mod-3 gate and the private-hole construction persist, and every other relevant wheel is stationary. The scale is independent of which alternative or proper subfamily is chosen.

## Exact p=241 control

```js
const p=241;
const Q=new Set(Array.from({length:(p-1)/2},(_,i)=>(i+1)**2%p));
const S=[-44,-43,-42,-41,-40,-35,-30,-25,-20,-15,-10,-5,0].map(x=>(x+p)%p);
const A=[...Q].filter(a=>!S.includes(7*a%p)), hit=new Uint16Array(p);
for(const s of S)hit[s]++;
for(const a of A)for(let j=1;j<=8;j++)hit[j*a%p]++;
if(A.length!==116||hit.some(v=>!v)||A.some(a=>hit[7*a%p]!==1))throw Error("wheel");
```
This is wheel admissibility with a common marked origin per proper family; it neither realizes the branches by consecutive primes nor implies any first hit at the original prime wall.

## A universal all-full upper bracket

At any prime p>8, an inclusion-minimal filling family of r **full** width-eight alternatives has r distinct nonzero mark residues and r distinct private holes, all measured relative to the same seam. In the bipartite helper graph (mark a, residue x), with an edge if x=j a for 1≤j≤8, each private hole has exactly one selected mark neighbor and seven unselected neighbors. Each unselected nonzero mark is adjacent to at most eight private holes. Therefore
```
7r ≤ 8(p−1−r),         r ≤ floor(8(p−1)/15).
```
The prefix only removes possible private holes; it cannot evade this bound. Thus on the primes constructed above the maximum all-full obstruction arity lies between (p−1)/2−5 and floor(8(p−1)/15). The construction is not claimed to attain the upper endpoint.
