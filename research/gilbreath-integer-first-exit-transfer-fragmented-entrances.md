# Exact first-exit gluing can have a fragmented entrance domain

The [dyadic orientation checksum](https://github.com/eliottcassidy2000/math/blob/5c07c47950e357cd3520da1601f8912dc331d3a4/research/gilbreath-marked-reflection-bit-and-prime-packet-rival.md) is a two-state transfer for residue detection. Here is the corresponding **integer** transfer for a marked wall safety bound, and a reason why simply replacing parity by an entrance interval is invalid. This is a theorem for supplied even driver tapes, not a prime-gap realization or a prime-2 wall proof.

Fix odd H≥1. The admissible incoming walls are odd integers a from 1 through H. A supplied driver b is nonnegative and even; the update is a↦|a−b|. Record the first address at which the wall exceeds H, or ∞ if none. For a block P, its exact transfer is the partial map T_P on safe entrances: on each input record either its first exit address, or its full last wall value. It is essential that an input with an earlier exit is never put back into the live list by a later return.

The multiplication of such transfers is exact. For PQ, if P already returns an exit use its address. Otherwise feed its exit-free terminal value into Q and add |P| to any exit reported there. If both survive, return the final signed-independent integer height. This is an associative composition because it is just composition of maps with an absorbing addressed exit. The live entrance domain of PQ is Dom(T_P) intersected with the preimage of Dom(T_Q), not the overlap of two independently observed height ranges.

## Sharp state distinction, and a fragmented example

For H=2M−1, all M possible safe incoming heights are distinguishable by future safety. For a<a' choose the one-driver continuation b=H+a'. It is even and at most 2H. At a' the successor is H, whereas at a it exceeds H. Therefore any exact interface that must answer future first-exit questions for arbitrary supplied drivers has at least M different safe states. The partial transfer above uses precisely those heights as its live states; an exit also retains its time label.

Even when all drivers are ≤2H, the set of entrances that survive a **single** block need not be an interval or a bounded union of intervals. Let M=2^k with k≥2 and H=2M−1. Use the descending folds
```
M, M/2, …, 4
```
followed by H+3. All intermediate folds stay within [1,H] on odd entrances. After the descending folds the result is 3 on a≡1 or 7 (mod 8), and 1 on a≡3 or 5 (mod 8). For the fold at 4 this follows by direct inspection of [1,7]; preceding folds at multiples of 8 send a to ±a mod 8 and keep that pattern. The last driver sends 3 to H and 1 to H+2. Thus the survival pattern in increasing entrance order is
```
1 0 0 1 | 1 0 0 1 | … | 1 0 0 1
```
with exactly M/4+1 interval components. All these first exits occur at one specified final address, not at arbitrarily reassigned depth. This is a literal dyadic/Ferrers distinction: a compact bend rule can encode many distinct entrance intervals, but the convex hull would restore prohibited states.

## Realization as a prime-admissible gap template

Any strictly positive supplied even driver list b_0,…,b_(l−1) is a literal left column of an even absolute-difference triangle. Put g_i=Σ_(j≤i) binom(i,j)b_j. At the t-th level the input at position i is Σ_(j≤i) binom(i,j)b_(t+j), by Pascal's identity and nonnegativity. Thus b_t occurs at the required physical position i=0. Apply this to the fragmented block above. Dilate the gaps, safety height and chosen entrances by an odd product of all odd primes up to the number l+1 of marked odd sites. Every small wheel then sees just one residue among the marked sites; larger primes automatically omit one. So the fragmented map occurs on a genuine integer gap template that passes every prime wheel. Each entrance here corresponds to a different synthetic initial wall mark to the left of that same gap tape. This last step asserts admissibility, not unconditional occurrence as consecutive primes.

## Sharp refinement when all rejections are at one address

If every entrance survives all steps except possibly the final one, the exact maximum number of live intervals is **floor(M/4)+1**, for every M. This differs from the [maximum ceil(M/3) with several possible failure addresses](https://github.com/eliottcassidy2000/math/blob/9b99a7ffe844d631b94e262d663da3cec5501d25/research/gilbreath-first-exit-sharp-maximum-entrance-fragmentation.md).

Follow any three consecutive odd entrances through the pre-final folds. At every stage their images are either three consecutive odd integers in monotone order, or an adjacent pair has coalesced. Indeed a reflection about an even center can fold such a triple only across a half-integer in the odd-address index, where it creates an adjacent equality. Once that equality occurs it persists. The final legal condition on the current safe interval [1,H] is a one-sided threshold a≥b−H. Thus neither 010 nor 101 can occur on three consecutive initial addresses. All internal runs of either symbol must have length at least two. With k live components there are at least 2k−2 live entries and 2k−2 dead entries, proving k≤floor(M/4)+1.

For equality take the smallest power of two K≥M and use the earlier descending folds from K down to 4, still at safety height H=2M−1, and the final driver H+3. For M≥3 all pre-final drivers are ≤H; the result is the original 1001 pattern truncated to M entrances, with exactly floor(M/4)+1 components. The cases M=1,2 have one live component directly. The Pascal realization and odd dilation above apply unchanged to these closures.

The case H=1 is exceptional in a useful way: there is only one live state, so the first nontrivial driver threshold can be carried without retaining an entrance distribution. This explains why the exact first crossing at the original wall can be attached to an address directly, while a proof that changes the entrance chart at a larger height cannot merely reuse the binary checksum.

```js
for(let M=4;M<=1024;M*=2){
 const H=2*M-1, flags=[];
 for(let a=1;a<=H;a+=2){
  let y=a;
  for(let b=M;b>=4;b/=2){y=Math.abs(y-b);if(y>H)throw Error("early exit");}
  y=Math.abs(y-(H+3));flags.push(y<=H);
 }
 if(flags.filter((c,i)=>c&&!flags[i-1]).length!==M/4+1)throw Error("components");
}
```
