# Exact dense count-vector rule on a common domino phase

[Weil's tight-boundary construction](https://github.com/eliottcassidy2000/math/commit/2990a9bbae1539a6a4edf27d76d13f352d92527c) asks what happens well inside the dense regime M>q. One broad constructive answer: use the **same disjoint physical phase** in every layer. This gives a closed criterion and the exact cycle spectrum for prescribed labeled counts, even when M is much larger than q. It is not a claim that every failure of one phase is an obstruction in the unrestricted model.

Let q≥3, h=floor(q/2), and use the h disjoint edges (0,1),(2,3),… in each of B≥1 labeled layers. Prescribe 0≤n_i≤h, M=sum n_i. Put

    d_odd  = min over odd subsets S of [B] of
               sum_{i in S}(h−n_i) + sum_{i not in S}n_i;
    d_even = same minimum over even subsets S.

Then the exact possible numbers of cycles at wrap +1 are 1+k, where

    max(M mod 2, h−d_odd) ≤ k ≤ min(h−((h−M) mod 2), d_even),
    k ≡ M (mod 2).

The mod convention is 0 or 1. Each minimum is computed in O(B): take the nearer endpoint in each coordinate, adjusting subset parity if needed at cost min_i |h−2n_i|. Thus a Hamilton circuit exists in this subfamily iff M is even and d_odd≥h. For any even total satisfying n_i≤M/2, the least common-phase capacity is

    h_min = max( max_i n_i,  ceil max_{|S|≥3 odd} (2 sum_{i in S} n_i−M)/(|S|−1) ),

with the empty second maximum omitted; in the cycle problem use q≥3. For example all B even and n_i=n use h=n, whereas all B odd≥3 and n_i=n with n even use h=ceil(Bn/(B−1)). For B=5 and n=20, 100 domino occurrences fit with Hamilton closure from q=50, not just near q=100.

## Proof and a constructive repair

Write the layers as rows of a binary B×h matrix; their row sums are fixed. Each column corresponds to a transposition shared by those rows. Since the different physical transpositions are disjoint they commute, and the product uses exactly the odd columns. At wrap +1 these odd swaps have no interlacements, hence k of them give 1+k cycles by the time-split test, or by splitting the original cycle separately at its disjoint adjacent arcs.

Let S be any odd binary column vector. The total Hamming distance of all h columns to S is the displayed cost d(S), depending only on row sums. Every even column differs from S, so k≥h−d(S). Likewise comparison with an even S gives k≤d(S). Parity is fixed by M.

To attain the lower bound, start with any row-sum filling. If at least two odd columns differ, choose a row in which they differ and swap those bits; both columns become even. Otherwise all odd columns coincide in a word S. If there are at least two and an even column T differs from S in at least three places, swap one disparate row bit between T and one odd column. It turns T odd and S even. The new odd column still differs from the remaining S, so one more two-column swap removes the two odd columns. Repeat. At termination either k≤1, or all odd columns are identical S and every even column is at distance exactly one. In the second case d(S)=h−k, saturating a lower bound. This is an explicit algorithm using at most two swaps per canceled pair. To attain the upper bound, complement one whole row before applying the same algorithm: it exchanges even and odd column vectors, and changes k to h−k. Finally, all fillings with fixed row sums are connected by within-row swaps, each changing k by 0 or 2 in magnitude. This gives all the intermediate values and, by permuting columns, every prescribed XOR word of the attainable weights.

The capacity formula is the inequality d(S)≥h rearranged. Odd singleton sets give the standard pair-balance condition n_i≤M/2. Larger odd cuts explain exactly why dense layer vectors can force a switch of construction even when no individual layer is too large. Only the common-phase obstruction is asserted here.

## Finite exact replay

This independently propagates all attainable XOR words for 38,922 row-sum vectors and checks both interval endpoints and each word within the cube.

```js
const w=x=>{let k=0;for(;x;x&=x-1)k++;return k;}
let cases=0,dense=[];
for(let h=1;h<=7;h++)for(let B=1;B<=6;B++){
const L=Array.from({length:h+1},()=>[]);
for(let m=0;m<1<<h;m++)L[w(m)].push(m);
function walk(n,D,reach){
 if(n.length<B){for(let k=0;k<=h;k++){let t=new Set();for(const x of reach)for(const y of L[k])t.add(x^y);walk(n.concat(k),D+k,t)}return}
 let lo=Infinity,hi=-1;
 for(let mask=0;mask<1<<B;mask++){
  let dist=n.reduce((s,x,i)=>s+((mask>>i&1)?h-x:x),0);
  if(w(mask)%2)lo=Math.min(lo,dist);else hi=Math.max(hi,h-dist);
 }
 const min=Math.max(D%2,h-lo),max=Math.min(h-((h-D)&1),h-hi);
 for(let z=0;z<1<<h;z++){let k=w(z);if(reach.has(z)!==(k>=min&&k<=max&&k%2===D%2))throw [h,B,n,z,min,max];}
 cases++;
}
if(h+B<=10)walk([],0,new Set([0]));
}
console.log({cases});
```
