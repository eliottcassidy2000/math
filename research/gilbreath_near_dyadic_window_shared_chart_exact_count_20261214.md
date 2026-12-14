# One situated Rule 90 chart for a full window below a dyadic apex

Extend the [single-target sparse chart](https://github.com/eliottcassidy2000/math/blob/d47d5701bbe4904ac684638ca5ee17df21dc7f69/research/gilbreath_sparse_rule90_lift_chart_count_20261214.md) and the [nested dyadic shells](https://github.com/eliottcassidy2000/math/blob/708fc641652e69685dbe8dfff31bbbb278fe566d/research/gilbreath_dyadic_wall_shell_rank_one_xor_per_scale_20261214.md). The intervening wall can be sampled on entire windows of width M=2^b, not just at the all-ones depths. One union chart at height scale 2^S services every window of that fixed width from scale b onward (ignore negative depth). Its number of eligible gate centers is exactly, with m=S−b,
```
G(S,b) = [3^m M(5M−1) + M(M−1)]/4 − 2^m M².
```
Width one gives 3^S−2^S. Width 2^S gives the full triangle (4^S−2^S)/2. Adding both parents and the output for each center gives an explicit sufficient lower-residue chart of at most 3G cells, besides initial inputs if not already supplied. This counts sites for this situated chart, not a lower bound for arbitrary encodings of it.

## Counting proof

Write gate depth a=t+1≥1 and column i≥0. At target N=2^S−1−δ Lucas gives odd transport exactly if a+δ and i have disjoint bits, and their OR is less than 2^S. Thus for each i take the submasks of its S-bit complement and shift this set left by each δ=0,...,M−1. The same condition shows window charts are nested in S for fixed b.

Include a=0 temporarily. Split i into high I and low j∈[0,M). The admissible high blocks are A={submasks of the m-bit complement of I}. For a block X∈A, the permitted lower addresses of a+δ have minimum 0 and maximum M−1−j. Thickening all of them left by M−1 fills a continuous integer interval, since their gaps are at most M. This produces a prefix of length M−j in X and, when X>0, a tail of length M−1 in X−1. These overlap in length M−1−j when both consecutive high blocks are allowed.

Summed over I, |A| gives 3^m, and the number of preceding blocks gives 3^m−2^m. For overlaps, sum over X with both X and X+1 allowed. If X has k trailing ones, the union of X and X+1 has all its bottom k+1 bits occupied, so summing allowed I over the other bits gives 3^(m−k−1); total (3^m−1)/2. Summing low j gives terms 3^m M(M+1)/2, (3^m−2^m)M(M−1), and an overlap subtraction (3^m−1)M(M−1)/4. Finally remove the 2^S sites with a=0 (all were counted via δ=0). The formula passed 1,684,764 candidate-site checks for S≤9 and all b≤S. The scale is Θ(M²3^(S−b)), interpolating between Sierpiński and full triangular area.

## Actually observed prime cones

Given situated low residues modulo H, the exact number of XOR queries needed for the joint outputs against free lift signs equals the binary rank of the matrix whose columns are the transport profiles across δ for gates with output H/2 mod H. Carries and original high-bit sums are held fixed. For the actual prime tapes through the dyadic scale shown and the 16 consecutive targets ending at 2^S−1, the ranks for H=2,4,...,256 are:

```
S= 9   16 16 16 16 14  0 0 0
S=10   16 16 16 16 16  0 0 0
S=11   16 16 16 16 16  9 0 0
S=12   16 16 16 16 16 16 2 0
```
At S=12 and H=4, 1,000,815 gate centers contribute to the joint transport matrix. At H=128 two suffice for rank two, and H=256 has none in this window. The actual primes end at 38,891 at scale 12. These are ranks of observers on the supplied prime-derived low chart, not claims of freely varying actual prime comparisons or a method for proving the signs cancel on an infinite wall.

## Archive routes and replay

[Lucas interval Hall](https://github.com/eliottcassidy2000/abstract-structures/commit/adaefe40efbae17110ec3c8b2d883df0789a77d3) motivates replacing sparse within-block supports by contiguous intervals only after the translation is taken. [Growing-wheel seam counts](https://github.com/eliottcassidy2000/abstract-structures/commit/5ab63b369bf5220607f6fd3dc7f1ae39557170cc) suggest charging only genuine overlaps of adjacent blocks. [One-gap residue gluing](https://github.com/eliottcassidy2000/abstract-structures/commit/449ac6b73e75b844eae8a52d7705d3458a9afbba) motivates separating coordinate chart size from what certified data can pass through an overlap.

```js
function wall(s,b){
 let N=(1<<s)-1,M=1<<b, lim=100000, S=new Uint8Array(lim),P=[];
 for(let p=2;P.length<N+2;p++)if(!S[p]){P.push(p);for(let q=p*p;q<lim;q+=p)S[q]=1;}
 let w=P.slice(1).map((p,j)=>p-P[j]), Hs=[2,4,8,16,32,64,128,256],
 banks=Hs.map(()=>Array(M).fill(0)), shell=Hs.map(()=>0);
 for(let a=1;a<=N;a++){
  const z=w.slice(1).map((p,i)=>Math.abs(p-w[i]));
  for(let i=0;i<z.length;i++){
   if(!z[i])continue;
   let ord=31-Math.clz32(z[i]&(-z[i]));if(ord>=Hs.length)continue;
   let c=0;for(let d=0;d<M&&a+d+i<=N;d++)if(!((a+d)&i))c|=1<<d;
   if(!c)continue;shell[ord]++;
   let bank=banks[ord];for(let v=c;v;){let t=31-Math.clz32(v);if(bank[t])v^=bank[t];else{bank[t]=v;break;}}
  }
  w=z;
 }
 return {s,b, prime:P.at(-1), ranks:banks.map(x=>x.filter(Boolean).length),active:shell};
}
console.log([wall(9,4),wall(10,4),wall(11,4),wall(12,4)]);
```
