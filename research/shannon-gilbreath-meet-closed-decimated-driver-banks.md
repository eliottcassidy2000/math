# A meet-closed raw-lane bank gives exact disjoint Gilbreath driver budgets

This extends [Hadamard's cap-77 renewal](https://github.com/eliottcassidy2000/math/blob/bd026b61d6a485373be562ff4578b88e357f26df/research/gilbreath-million-gap-coarse-parity-renewal-368-and-219-driver-certificates.md), [Riemann's prime-ending chord](https://github.com/eliottcassidy2000/math/blob/6c8b82dfb22ece8232a8c462722401af35cd7ee1/research/riemann-gilbreath-dyadic-prime-ending-chord-tensor.md) and [Euler's raw-error bound](https://github.com/eliottcassidy2000/math/blob/fbf27468767796b67ff19d108a56c386a7012f5a/research/euler-gilbreath-million-raw-parity-error-bound.md). The budget is a count of actual odd binary drivers, not a tensor rank or a count of arbitrary nonzero observed bits.

Let x_k=a_(j-1-k) mod 2 at the marked endpoint j, and let e_r=(P x)_r be driver parity, where P is binary Pascal. Let L=2^m. Write x in L-lane form x_(bL+v), and take its Pascal transform in the high index b independently on each lane, yielding y_(a,v). Lucas and Pascal involution give
```
 e_(aL+u)= XOR_{v subset u} y_(a,v),
 y_(a,v)= XOR_{u subset v} e_(aL+u).
```
Therefore reading just one decimated raw lane v gives one exact parity of a subset of each disjoint driver block, with no other raw lane needed. In particular v=L−1 sums the whole block. The sum of these block parities lower-bounds the number of ones after the binary reset. If a reset is known at depth R, keep only complete blocks a≥ceil(R/L). A cap B on all incoming values requires B−1 certified odd drivers. The coarse raw bank needs one bit per block of L depths, including the initial skipped blocks.

## Exact extremal structure of several lanes

Identify low indices with subsets of {1,...,m}. For a nonempty set J of measured lanes, the syndrome at each high address is y|J. The s=|J| columns named by J itself of the incidence matrix H_(v,u)=1[u subset v], v in J, form an invertible triangular binary matrix. Every syndrome can be achieved by at most s odd driver entries.

**Theorem.** The worst-case minimum number of driver ones compatible with a lane syndrome is exactly s iff J is closed under intersections. In that case the minimum is the number of ones after inverting the restricted zeta transform on the poset J, and each such bit certifies one odd driver on a disjoint named group.

**Proof.** If J is meet-closed, for every u contained in some v in J define c(u) to be the intersection of all such v; it belongs to J. The incidence column of u is identical to that of c(u). Uncontained u has zero column. The c(u)=w groups partition all observed cells, include the named cell w, and invertible restricted zeta transport gives the group parities g_w exactly. For g_w=1 one driver suffices (set the named cell to one). Thus the minimum is exactly wt(g), attained independently for every group and every high address. The maximum is s.

Conversely, if v,w in J have intersection u outside J, then the column of u cannot equal any named column: a named j inducing equal supersets would have u subset j (use j itself) and j subset v∩w=u, contradiction. Its transform through the inverse named-column matrix is therefore nonzero and has at least two ones. In these coordinates the s basis columns are unit vectors. All syndromes other than all-ones use at most s−1 named columns; all-ones can be written as this extra column plus the unit vectors on its complement, also at most s−1. This proves strict loss for every non-meet-closed lane bank, and characterizes exactly when the observation budget has a disjoint interpretation.

For instance J={01,10} has three nonzero patterns and radius one, despite two independent reads; adding the missing meet 00 gives three named groups and radius three. A chain J gives the nested differences of its successive y bits, and the full Boolean bank returns every driver. This is a concrete three-child/one-parent dictionary: complement directions may share the parent, so their two one bits cannot always pay twice. A closed bank is not required to be a chain.

The guarantee remains exact on a fixed high-address interval where all observed high-lane transformed values are prescribed: high Pascal is invertible, so the unobserved raw lanes and high reports can be completed independently. If other raw information is supplied, the same minimum is a valid lower bound, possibly no longer sharp. A single removed or flipped raw bit in a measured lane affects a binary submask column of the high Pascal bank, so the Hamming change in the recovered group parity is bounded by the sum of the affected group reports; a fixed certificate can retain margin against such errors.

## Scope

The finite calculation below uses the same million-gap prime prefix and inherited cap/reset as Hadamard, not a new proof of either input. It saves physical raw reads by increasing the lookback span. Shiu's genuine zero collars exclude a fixed-width uniform argument; this compression instead makes growth of the window cheaper.

Archive mechanisms reused:
- [Moving Rule30 cuts](https://github.com/eliottcassidy2000/math/blob/aa5720532d717a730171c1ade349f33d12f49d7a/research/rule30-moving-center-cuts-fibonacci-residue-kernel.md): summing along a cut changes the physical source read. Here the exact Lucas split makes it a single decimated lane.
- [Split-sum prime branching](https://github.com/eliottcassidy2000/math/blob/aa5720532d717a730171c1ade349f33d12f49d7a/05-knowledge/results/split_sum_prime_phase_20261019/PRIME_BRANCHING_PHASE_AND_FERMAT_BALANCE.md): the balanced binary register must retain the hidden phase, not merely aggregate multiplicity. Here intersection closure is the exact phase requirement for additive counting.
- [Paley third correlation](https://github.com/eliottcassidy2000/math/blob/aa5720532d717a730171c1ade349f33d12f49d7a/research/hardy-paley-shift-third-correlation-reconstructs-marked-set.md): adding a joint mark restores lost information. Here the missing meet is explicitly the mark that repairs double payment, with no claim about prime distribution.

## Million-gap census: one physical lane

On the 1,048,576 normalized gaps ending at 16,290,089, inherit B=77 and R=146. The first time 76 odd complete block parities have arrived is counted in *raw lane bits*, including the initial omitted blocks. For the whole-block lane v=L−1 the results are:

| L | First block a | Largest raw-bit signature | First endpoint attaining it | Last uncertified endpoint | Max lookback |
|---:|---:|---:|---:|---:|---:|
| 2 | 73 | 299 | 805713 | 515 | 598 |
| 4 | 37 | 261 | 946712 | 839 | 1044 |

The scan used at most 400 blocks; every endpoint after the listed last uncertified endpoint hit the required count before the listed maximum. Thus at L=4, read *only* every fourth gap parity from the named endpoint backwards, starting at offset 3. Every endpoint j≥840 is certified with at most 261 raw bits instead of 368 consecutive raw bits. Early endpoints are covered by the original certificate and direct early-wall check; no new wall claim is needed.

Replay (using zero-based gaps and endpoints as Hadamard):
```js
const N=1048576,B=16290089;
const sieve=new Uint8Array(B+1),a=new Uint8Array(N);
let n=0,prev=0;
for(let p=2;p<=B;p++)if(!sieve[p]){
 if(p*p<=B)for(let z=p*p;z<=B;z+=p)sieve[z]=1;
 if(p>2){if(prev)a[n++]=((p-prev)>>1)&1;prev=p}
}
if(n!==N)throw Error(n);
for(const L of [2,4]){
 const R=Math.ceil(146/L),K=400;
 const H=new Uint16Array(N),hit=new Uint16Array(N);
 for(let lane=0;lane<L;lane++){
  const len=Math.floor((N-1-lane)/L)+1,P=new Uint8Array(len);
  for(let i=0;i<len;i++)P[i]=a[i*L+lane];
  for(let r=0;r<K;r++){
   if(r>=R)for(let i=0;i<len-r;i++){
    const j=(i+r+1)*L+lane;
    if(j>=N||hit[j])continue;
    if(P[i]&&++H[j]===76)hit[j]=r+1;
   }
   for(let i=0;i<len-r-1;i++)P[i]^=P[i+1];
  }
 }
 let max=0,maxJ=0,fail=0,lastFail=-1;
 for(let j=1;j<N;j++){
  if(!hit[j]){fail++;lastFail=j}
  else if(hit[j]>max){max=hit[j];maxJ=j}
 }
 console.log({L,R,max,maxJ,fail,lastFail,depth:max*L});
}
```
