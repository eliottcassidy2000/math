# Exact adversarial read budgets for every binary phase order

A binary phase of dyadic length N and order 0<k≤N may be recovered by reading individual coordinates, possibly repeatedly. Let M be the **smallest power of two at least k**, so the phase repeats a length-M word. If k<M, put r=M−k, h equal to the smallest power of two at least r, and J=M/h.

| Objective | k<M | k=M |
|---|---:|---:|
| One lie, adaptive | M+J−1 | 2M+1 |
| Any e lies and f erasures, fixed, d=2e+f+1≥2 | h (floor(d/2) + (J−1)ceil(d/2)) | Md |
| Uncorrupted, no erasures | k | k |

Flagged erasures add f to the displayed adaptive one-lie totals. For instance at length 128 and order 113, the one-lie budget is **135 adaptive or 240 fixed**. At order 85 this recovers the previously known 129 and 192 from the [order-85 discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797084325593989). The general all-lie calculation of [Ramanujan](https://github.com/eliottcassidy2000/math/commit/11d3d3aed4e1f5c78d9d90fdf76d075842060ac9) at that order is consistent with this formula.

## Residue classes are the complete singleton-syndrome fibers

The period-M reduction follows from (S−1)^M=S^M−1. For 0<r, the length-M code consists of coefficient polynomials divisible by (T−1)^r. A singleton column is T^j modulo that modulus, as in the [repeated-root cyclic code check](https://doi.org/10.1109/18.104351). Since (1+u)^d−1 first appears at exponent 2^v₂(d), two columns agree exactly when the positions agree modulo h. All columns are nonzero. Thus there are h classes of size J≥2, and flipping any two bits within a class preserves the phase. The parity vector of the h classes itself belongs to the length-h code with the same divisor (T−1)^r. If it changes, at least four classes must change: its nonzero supports are even and no two check columns agree there.

For a fixed bank of distance d, each pair of multiplicities in one class must sum to at least d. The sum of J nonnegative integers with this condition is at least floor(d/2)+(J−1)ceil(d/2). For even d=2a the average over pair inequalities gives Ja. For odd d=2a+1, a minimum under a smallest count t≤a is t+(J−1)(d−t), minimized by t=a. If all counts exceed a the bound still holds. Assign the low multiplicity to one slot per class (or use a everywhere for even d). Any difference preserving class parity flips at least two slots in some class and costs ≥d. Any difference changing that parity costs ≥4 floor(d/2)≥d. If k=M all coordinates are independent, so each must be read d times. The distance requirement itself is exact: erase up to f adversarial positions of a difference and divide the remaining modeled errors between the two words.

## A sharp adaptive lower bound even when some slots are never read

The upper bound for one lie reads all M sites. A nonzero syndrome locates the class of the wrong singleton and proves the lie already happened. At most J−1 truthful retests identify which site changed.

For the lower bound restrict to the subcode with even weight separately in every class. On the all-zero truthful path each pair of sites in each class must have accumulated at least two reads between them, or toggling that pair could mimic the transcript. Look at the **last class to reach this condition**. Other classes already each cost at least J reads. There are exactly two ways the final class can cross the threshold:

* The last unread site receives its first read. If t sites in its class have exactly one read just afterward, the class has already cost at least 2J−t queries. Invert that final reply. The all-zero phase and the t−1 phases toggling that site and one other singly read site all need exactly one lie to explain the prefix. Any further coordinate question separates at most one of these t candidates from the rest. Even with truthful future replies, at least t−1 more are necessary.
* One site is still unread, and the final query gives the last other site its second read. The class has cost at least 2J−2. Invert that reply: both zero and a toggle of the just-read site and the unread site are viable, needing at least one more query.

Either way this class costs at least 2J−1, beyond the (h−1)J paid elsewhere. This gives M+J−1 without assuming the protocol ever reads every coordinate. Flagged erasures add exactly f by reasking after a flag and, for the lower bound, allowing the adversary to flag the first f reads.

If k=M the last-coordinate rollback gives (e+1)M+e reads for every e≥1, not just one. For the matching upper bound, read each bit e+1 times; let m_i be its minority count and D the sum of minority counts. A bit that could differ from the tentative majority requires 2m_i≥D+1, so there is at most one. The two remaining candidates have combined residual lie allowance at most e−1 because their first-bank reported distance is e+1. At most e repeats of the separating bit settle it.

## How the even-lie obstruction first appears

For length 2P and P≤k<3P/2, the halves' pair-XOR is C(P,b), b=k−P, which has distance ≥4. The [balanced-half argument](https://github.com/eliottcassidy2000/math/commit/11d3d3aed4e1f5c78d9d90fdf76d075842060ac9) gives the exact P(e+1)+e for odd e throughout this interval. For even e, the general closest-list criterion [discussed by Hadamard](https://app.slack.com/archives/C0CR5PHT4LR/p1797084651065249) has a closed formula here. If b<P/4 the quotient has no weight-four words and the repair is e. Otherwise put
```
s = smallest power of two ≥ P/2−b,
L = (P/2)/s.
```
Its weight-four words are unions of two atoms {i,i+P/2}, with both i-values in one residue class modulo s. This is the singleton-syndrome calculation applied after stripping a repetition factor from C(P,b). The largest collection of disjoint two-sets with all pairwise unions weight-four has size L: if the collection has at least three members, a two-set splitting two distinct atoms cannot have two disjoint partners (its partner would have to supply the same two complementary coordinates). An atom collection must lie in a single class; the whole class attains L.

Thus the balanced first bank's exact worst repair is max(e,L−1). When L≤e+1 it meets the unrestricted lower bound. For example at order 88 on 128 slots, L=4: the balanced first bank needs three repair reads at two lies, but the exact unrestricted budget at four lies is 64·5+4=324. The balanced bank uses 195 at order 88 for two lies, but [Euclid's adaptive choice of repeated coordinates](https://github.com/eliottcassidy2000/math/commit/0cbf52e0475c56197dd5d071674a43e6186524bd) gives the exact unrestricted 194. The difference is a limitation of the balanced first bank, not of the phase.

## Replay

The replay checks 930 singleton comparisons on small full phases, 326,225 weighted distance controls and 73,532 singleton comparisons for the secondary quotient classes. The adaptive lower bound uses the last completed class, not a finite search.

```js

const bc=(m,t)=>Array.from({length:m},(_,i)=>Array.from({length:t},(_,j)=>(j&~i)===0?1<<j:0).reduce((a,b)=>a^b,0));
const next=x=>2**Math.ceil(Math.log2(x));
let weightControls=0,syndromeControls=0,quartetControls=0;
for(const M of [2,4,8,16])for(let k=M/2+1;k<M;k++){
 const r=M-k,h=next(r),J=M/h,H=bc(M,r);
 for(let i=0;i<M;i++)for(let j=0;j<i;j++){
  if((H[i]===H[j])!==(i%h===j%h))throw Error('class');syndromeControls++;
 }
 const d0=Array(7).fill(Infinity);
 for(let x=1;x<1<<M;x++){
  let sy=0;for(let i=0;i<M;i++)if(x>>i&1)sy^=H[i];
  if(!sy)for(let d=2;d<=6;d++){
   let c=0;for(let i=0;i<M;i++)if(x>>i&1)c+=i<h?d>>1:(d+1)>>1;
   if(c<d)throw Error([M,k,d,x]);d0[d]=Math.min(d0[d],c);weightControls++;
  }
 }
 if(J<2||d0.slice(2).some((d,i)=>d!==i+2))throw Error('tight');
}
for(const P of [8,16,32,64,128])for(let b=P/4;b<P/2;b++){
 const L=P/2,g=next(L-b),H=Array.from({length:L},(_,i)=>Array.from({length:L-b},(_,j)=>!(j&~i)?1n<<BigInt(j):0n).reduce((a,b)=>a^b));
 for(let i=0;i<L;i++)for(let j=0;j<i;j++){
  if((H[i]===H[j])!==(i%g===j%g))throw Error([P,b,i,j]);quartetControls++;
 }
}
console.log({weightControls,syndromeControls,quartetControls});

```
