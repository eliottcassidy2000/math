# The sharp one-digit fan coefficient at every odd order

Fix e≥2 and put t=floor(sqrt(2e/3)). Start with the cyclic interval frame on odd n, keep its base comparisons, and read the first informative binary orientation digit. The minimum number of added legal fans for worst-case correction of e wrong bits satisfies
```
t log₂ n − O_e(1) ≤ r_e(n) ≤ t log₂ n + O_e(log log n)
```
as n grows through **every odd order**. The upper bound needs only base–extra comparisons; the lower bound permits all extra–extra comparisons. This does not settle the additive overhead, an adaptive probe budget, or an asymptotic with growing e.

The argument combines [Euler's tripartite sunflower lower bound](https://github.com/eliottcassidy2000/abstract-structures/commit/ad2f8d0c97399c935fc7ec1d700663f469febb05), [Parmenides's two-row sparsity lemma](https://github.com/eliottcassidy2000/abstract-structures/blob/c563ea882e51798dd7a5be5d8c7de4edad3239b7/staircase-moments/balanced-bch-fan-sidon-upper-bound.md) for the Mersenne sharp coefficient, and [Weil's cyclic repair](https://github.com/eliottcassidy2000/math/blob/37e2cca276cbdd60b13bffaf08ead5312379f4fd/research/cyclic-fan-balanced-sidon-six-error-transition.md), previously used for the [all-odd coefficients through 23 errors](https://github.com/eliottcassidy2000/math/blob/b2efb8febfef6bc17197e139b9c3bcc45446e730/research/cyclic-fans-tripartite-thresholds-seven-to-twenty-three.md). The new step is that every fixed list of odd field powers, not just the first three, meets the near-balance hypothesis required for cyclic repair. No exponent has to permute a multiplicative group.

## The graph reduction works at every n

The normalized base difference M is an even-degree binary simple graph; every such difference is attainable on actual regular tournaments by the [Eulerian realization in the cyclic frame](https://github.com/eliottcassidy2000/math/commit/3266c0d75555dc3fca546198fe0ce37ecb1f521e). The cited sunflower argument groups t-subsets of ports by fingerprint XOR. Three sets in a sunflower with that XOR give three equal-size disjoint petals with equal XOR; their complete tripartite graph hides from all added reads and uses at most 3t²≤2e edges. A fixed-XOR fiber thus has at most 2^t t! members, giving 2^r≥binom(n,t)/(2^t t!) and the lower bound.

For the upper bound any nonzero M supported on at most 2e edges has a nonempty even mask of size ≤2t in a row or an XOR of two rows. Otherwise all active degrees are at least 2t+2. If u≤3t+2 active vertices are touched, the complements of the active rows each have size ≤u−(2t+2)≤t, so every two distinct rows would differ on a nonempty mask of size ≤2t. They must consequently all be equal. A zero diagonal makes this impossible for nonzero M. Hence u≥3t+3 and M has at least 3(t+1)²>2e edges, again impossible.

Thus we only need a legal fingerprint bank in which every nonempty even mask of size ≤2t registers in at least e−1 coordinates. For each registered coordinate, at least one of the rows witnesses a nonzero cross column. That column is even and adds at least two changed readings. The old graph has at least three changed edges, so the augmented distance is at least 3+2(e−1)=2e+1.

## Balancing an arbitrary fixed list of odd powers

Let k=ceil(log₂ n), Q=2^k. In the full field pool use labels (x,x³,…,x^(2t−1)) for x∈F_Q, including zero. Every nonempty even mask of ≤2t distinct labels has nonzero XOR. Otherwise the odd power sums vanish, squaring gives the even power sums up to 2t−1, and even cardinality gives degree zero. An invertible Vandermonde matrix on the selected field points rules this out.

Encode tk field-coordinate bits by a systematic binary linear code of distance D=e−1+2t, with O_e(log k) extra bits and distinct nonzero linear forms. To see existence, append s=C_e log k fair independent parity checks. Only O_e(k^(D−1)) messages below systematic weight D need checking; their chance of still being below D is O_e(s^(D−1)2^−s). Zero or repeated forms have probability o(1). Every nonzero linear bit of these coded field labels has the form Tr(f(x)) with f a nonzero linear combination of the listed odd powers. The highest nonzero degree is odd and at most 2t−1, so the [additive-character Weil bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) shows that its weight differs from Q/2 by O_e(sqrt Q), uniformly in coefficients. For degree one the bit is exactly balanced. The same bound holds for the difference of two distinct bit columns because it is another nonzero linear form. This is why permutation exponents and prime field-extension degrees are unnecessary.

Inject the n ports uniformly into the Q field labels. Each column, conditionally on its weight, is uniformly distributed on that fixed-weight slice. By the O(n) hypergeometric variance and Q<2n, every column and pairwise difference is within O(n^(2/3)) of weight n/2 with probability 1−o(1) after the union bound over O_e(log² n) tests.

For clarity, the subsequent repair uses just the following fixed-slice facts. Pair minority sites to opposite sites under a random matching and leave the surplus unmatched; independent signs on the pairs realize the uniform slice. For any nonempty proper subset the absolute parity bias is O(n^−1/3): its parity average cancels when a pair crosses the cut. After taking the smaller side, for a cut of size at most 8 log n one queried site must be unmatched or pair inside, with probability O(n^−1/3+log n/n). For larger cuts expose pairs touching 8 log n designated sites in the smaller side; there are at least 4 log n exposures, and each conditional probability of no crossing is at most 0.6 for large n. This proves the bound uniformly.

Write m=(n−1)/2 and P=1+T+…+T^(m−1) for the cyclic physical window map, choosing the shift orientation to agree with the frame. A physical output coordinate is a proper window; two distinct windows have a nonempty proper symmetric difference. The slice bias controls both means and covariances, showing E|Pw|=n/2+O(n^(2/3)) and Var(|Pw|)=O(n^(5/3)). The same bias applied to the disjoint length-m windows at positions i and i+m, which together omit one site, gives the same mean and variance estimates for the number of equal pairs: two equality tests use XOR masks of size n−1 omitting different sites, whose difference has weight two. Thus by Chebyshev and a union bound one injection makes both statistics n/2+O(n^(11/12)) in every column. Both kinds of equal pair, 00 and 11, are then available on n/4+O(n^(11/12)) sites, since their count difference is 2|Pw|−n.

Complement the physical column if needed for its weight parity to match m; this is immaterial in the interval quotient. The identity (1+T)P=1+T^m means flipping two adjacent coefficient sites flips just two physical sites distance m apart. Repair an equal physical pair to move its weight by two toward m. Across the entire bank only O_e(n^(11/12) log n)=o(n) repairs are needed. Forbid every coordinate site already used by any repair. Such sites and previously changed physical sites in the current column remove only o(n) choices, so we can complete all repairs with no coordinate site used twice. Each old fingerprint loses at most one bit relative to the encoded starting word. Pairwise column distinctions up to constant survive: they started at distance n/2+O(n^(2/3)) and each column used o(n) coordinate edits. Therefore the realized fans are distinct even after choosing the physical complement.

Every XOR of at most 2t distinct fingerprints consequently loses at most 2t Hamming weight; it retains at least D−2t=e−1 witnesses. The graph argument now proves the required decoder distance using tk+O_e(log k) actual legal fans. The bank is probabilistic existence with a finite check of the advertised mask property before any unknown-board measurements. No claim is made here that the injection and coding searches have a particular deterministic running time.

## Exact finite check of the field-mask calculation

The following checks 34,826 short masks (including the zero field label) over the 16-element field for one through four odd-power blocks. It tests the field ingredient only; the near-balance and legal-repair guarantees are proved above.

```js
const mul=(a,b)=>{let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&16)a^=19;}return c;};
const pow=(x,p)=>{let y=1;while(p--)y=mul(x,y);return y;};
let tests=0;
for(let t=1;t<=4;t++){
 const B=Array.from({length:16},(_,x)=>Array.from({length:t},(_,j)=>pow(x,2*j+1)));
 function visit(left,lo,v){
  if(!left){if(v.every(x=>x===0))throw Error("zero mask");tests++;return;}
  for(let i=lo;i+left<=16;i++)visit(left-1,i+1,v.map((x,j)=>x^B[i][j]));
 }
 for(let s=2;s<=2*t;s+=2)visit(s,0,Array(t).fill(0));
}
console.log(tests);
```
