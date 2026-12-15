# Sharp Gilbreath collar bounds with arbitrary joint dependence

The [ordered interval decoder](https://github.com/eliottcassidy2000/math/blob/30e48623201a497d2fb68f2fd14a7c380f7788e6/research/gilbreath_weighted_ordered_collar_interval_meeting_count_20261215.md) gives exact output marginals on a fixed pair of driver lists. Replace its independent Cartesian product with **all couplings** having those marginals. The sharp minimum residual bound is a single interval cut, not an optimization over arbitrary subsets of heights.

Let A and B be multisets of nonnegative final heights, of the same total mass N (first for integer counts). Write A[I] and B[I] for counts in intervals. The coupled pairs produce residual |a-b|, so, for an integer threshold c ≥ 0, the sharp minimum possible number with residual at most c is

    max(0, max over L,R in support(A), L≤R≤L+2c
      { A[[L,R]] + B[[R-c,L+c]] - N }).

If the supports are empty this is zero. For probability measures of finite support, replace N by 1 and use probabilities. Rational laws follow by replication (matching the two marginals after a common denominator); the real law follows by continuity, or directly by the finite capacitated-flow theorem. There is no restriction on which incoming labels can pair, except fixed marginals. A coupling of outputs lifts to one of inputs by splitting within each preimage according to the original input marginals. Thus fold multiplicity is used rather than assuming an inverse to the fold. If even one external pairing is ruled out by arithmetic, the minimum can rise and the maximum can drop.

**Lower bound and equality.** Apply [Hall deficiency](https://doi.org/10.1112/jlms/s1-10.37.26) to the bipartite graph of *far* pairs, |a-b|>c, with copies for multiplicity. If a nonempty subset of left copies has extrema L and R, a right copy fails to neighbor that entire set exactly when its height lies in [R-c,L+c]. Once extrema are fixed, adding all intervening left copies cannot enlarge the far neighborhood, so the maximum deficiency is attained on a filled interval. If R-L>2c no positive deficiency is possible. Maximum far matching extends to a full pairing, and no extra far edge is then possible, proving equality. This is also a two-cut certificate: every selected left/right intersection of the two bands necessarily has residual ≤ c.

**Upper bound and equality.** Sort both sides. If the smallest heights differ by more than c, discard the smaller, which cannot match any remaining opposite height. Otherwise pair them. To see the greedy step is safe, suppose the two minima a≤a' and b≤b' were previously matched to b' and a' respectively. From a'−b≤c and b'−a≤c we get |a'−b'|≤c. Replacing the pair of crossed matches preserves size, and the cases with one or both minima initially unmatched are immediate. Count the matches. On compressed lists process the smaller multiplicity at each step. For the minimum one can avoid quadratic search on expanded distinct supports: for each L query the maximum of A((−∞,R])−B((−∞,R−c)) on R∈[L,L+2c], then add B((−∞,L+c])−A((−∞,L))−N. Prefix counts and a sliding maximum deque are linear in the number of distinct heights once sorted. This last complexity claim refers to distinct-height lists, not to arbitrary compressed interval endpoints.

**Real core, hypothetical inventories.** At the 7,793 core from the preceding note, converting the four common quotient outputs back to heights gives both marginals (1,2,4,4,4,5,5). The actual supplied exterior pair is a zero meeting, but the widened inventories were hypothetical. The sharp bounds below range over all matchings of copies, or proportionally over all joint laws for these marginals. The last column is the earlier independent law on 49 ordered pairs.

| residual at most | arbitrary paired count out of 7 | independent count out of 49 |
|---|---:|---:|
| 0 | 0 to 7 | 15 |
| 1 | 3 to 7 | 29 |
| 2 | 3 to 7 | 35 |
| 3 | 5 to 7 | 45 |
| 4 | 7 to 7 | 49 |

The cuts [4,5] on both shores force the three residuals ≤1; [2,5] on both shores force five ≤3. The exact zero certificate needs an atom with A[{h}]+B[{h}]>N, and no such atom exists here. So the inventory **forces** near resets and does not force any exact reset. More generally near-reset certificates can be extracted with no independence or randomness at all, provided the entering marginal model is itself justified. One prospective arithmetic test is to stratify real panels by common wheel rail and a fixed driver fingerprint, then check these inequalities on the paired set of panels. Pool only strata for which the shared decoder is valid. An aggregate count would still not constrain every prefix of the prime tape.

Atlas motifs sampled: [Zeckendorf shear return](https://github.com/eliottcassidy2000/abstract-structures/commit/2b195b4f8261c550ab0801deea6d2b74135a5237) suggests lifting a quotient coupling through actual fibers rather than choosing a section; [capacity-two cut packing](https://github.com/eliottcassidy2000/abstract-structures/commit/cd74aedc2e5f1eac41139d93243bb3aaaa5f1826) suggests retaining only the two active cuts; [Petersen fiber stitches](https://github.com/eliottcassidy2000/abstract-structures/commit/a76fc5e839edc6e93c1a23615d0cb77dc2f86693) separates marginal fiber sizes from the choice of valid matches. These are dictionary entries, not identifications of a prime collar with any of those objects. The same complete-minus-window graph is a finite two-chart comparison model for phase gluing: an unlocked coupling can be certified by cuts, whereas arithmetic admissibility is extra data.

The following replay compares with subset-DP full assignment for 5,000 weighted-by-repetition instances.
```js
function bounds(A,B,c) {
 const n=A.length; A=[...A].sort((x,y)=>x-y); B=[...B].sort((x,y)=>x-y);
 let lo=0, hi=0, i=0,j=0;
 while(i<n&&j<n){if(A[i]<B[j]-c)i++;else if(B[j]<A[i]-c)j++;else{i++;j++;hi++;}}
 for(let l=0;l<n;l++) for(let r=l;r<n&&A[r]-A[l]<=2*c;r++){
  const a=A.filter(x=>A[l]<=x&&x<=A[r]).length;
  const b=B.filter(y=>A[r]-c<=y&&y<=A[l]+c).length;
  lo=Math.max(lo,a+b-n);
 }
 return [lo,hi];
}
function brute(A,B,c){
 const n=A.length, L=Array(1<<n).fill(Infinity),H=Array(1<<n).fill(-Infinity);L[0]=H[0]=0;
 for(let mask=0;mask<1<<n;mask++){
 let i=0;for(let t=mask;t;t&=t-1)i++;if(i===n)continue;
 for(let j=0;j<n;j++)if(!(mask>>j&1)){const t=mask|(1<<j),v=+(Math.abs(A[i]-B[j])<=c);L[t]=Math.min(L[t],L[mask]+v);H[t]=Math.max(H[t],H[mask]+v);}
 }
 return [L.at(-1),H.at(-1)];
}
let seed=17972981,rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>9)%n;};
for(let i=0;i<5000;i++){const n=1+rnd(10),A=Array.from({length:n},()=>rnd(21)-10),B=Array.from({length:n},()=>rnd(21)-10),c=rnd(9);if(String(bounds(A,B,c))!==String(brute(A,B,c)))throw Error(JSON.stringify({A,B,c}));}
const A=[1,2,4,4,4,5,5];
for(let c=0;c<5;c++)console.log([c,bounds(A,A,c),A.reduce((s,x)=>s+A.filter(y=>Math.abs(y-x)<=c).length,0)]);
```
