# The entire light workload ladder of the gap-18 ternary tensor code

This extends [Hadamard's first two weights](https://github.com/eliottcassidy2000/math/commit/03572d194ed03cfb26712373cd8e678d0fe0c156). The comparison block evaluates a tensor of s binary two-dimensional factors on all 3^s choices of a nonzero dual vector in each factor. Distinct block phases give the binary tensor product of the [3,2,2] parity code: three slices in any coordinate obey X+Y+Z=0. We count distinct flag weights W. For the depth-123 block, with s=5, every flag is repeated twice, so the actual scheduled comparison count is 2W.

Let D=2^s. **Every nonzero phase strictly below weight 2D is rank one or rank two, and conversely. Every phase at weight 2D is rank three and has exactly three nontrivial coordinates, tensored with weight-two factors on the others.** Here rank is ordinary tensor rank over F_2, not rank of the comparison map.

| Physical workload at s=5 | Block phases | Structure |
|---|---:|---|
| 64 | 243 | rank one |
| 96 | 1,620 | rank two, differing in two factors |
| 112 | 9,720 | rank two, differing in three factors |
| 120 | 9,720 | rank two, differing in four factors |
| 124 | 3,888 | rank two, differing in five factors |
| 128 | 4,860 | rank three, with three nontrivial factors |

There are no other nonzero workloads through 128. These are weights of the linear scheduling code, not rates of prime occurrences or outcomes of unsigned comparisons.

## Below twice minimum

A minimum word is a product of weight-two factors. Slice any light phase along the last coordinate. If a slice vanishes, the other slices coincide and the word is a product of a two-point factor with a light word one rank lower. Otherwise every slice weighs at least d=2^(s-1), and every nonminimum slice weighs at least 3d/2 (also follows immediately by slicing). Since the total is less than 4d, at least two slices have the minimum weight. Those two slices determine the phase and are rank one, so the full phase is a sum of two rank-one terms.

Two rank-one supports differing in k factors overlap in D/2^k places. Their XOR weighs 2D-2D/2^k. If k=1 it is itself rank one. If k=2 there are three unordered decompositions of a given phase: the interacting factor pair is an invertible binary 2-by-2 matrix, and its decompositions are indexed by unordered bases of its column space. If k>=3 the decomposition is unique: flatten along one differing factor; the two-dimensional tail span has only the two original pure directions because the tails still differ in at least two factors. This is the same binary matrix identity used in the [short-circuit classification](https://github.com/eliottcassidy2000/math/commit/242243849bff30bb4745565ba404815d1b0aacae).

Count unordered pairs at distance k as 3^s binom(s,k) 2^(k-1). Divide by three for k=2; for k>=3 there is nothing to divide. The rank-one weight has 3^s phases.

## Exactly twice minimum

If a slice vanishes, factor it off and descend. If no slice vanishes, two minimum slices cannot occur: their XOR always weighs strictly less than 2d. Three nonminimum slices would cost at least 9d/2. Thus there is exactly one minimum slice, A, and two second-weight slices, B and A+B. By the rank-two classification, B is a product except for one interacting pair of coordinates, on which its 3-by-3 array is the complement of a permutation matrix. Equality of the weights of B and A+B forces |support(A) intersect support(B)|=d/2.

On those two coordinates, the minimum slice occupies a 2-by-2 rectangle and intersects the second-weight support in two or three cells. On every other coordinate the two weight-two fibers intersect in either one or two cells. The value d/2 therefore forces agreement of the fibers everywhere outside the pair, and exactly two occupied cells in the rectangle inside the pair. The full phase factors down to three nontrivial coordinates. It is rank at most three (one pure term for A and two for B) and is not rank two since all rank-two phases weigh strictly less than 2D.

In three coordinates, choose the minimum slice among the three, the minimum rectangle in nine ways, then the permutation for B in two ways. Indeed the omitted permutation has two entries in the rectangle exactly when it pairs the excluded row with the excluded column. This gives 54 phases in a three-coordinate chart. They all have precisely three nontrivial axes (the two-coordinate code has no weight eight), so extending gives 54 binom(s,3) 3^(s-3) with no double-counting.

## Independent small replay

This directly enumerates all phases through s=4 and prints the weight counts at or below twice minimum.

```js
console.log((()=>{

const F=[1,2,3];
function flags(k){let a=[1];for(let j=0;j<k;j++){const s=1<<j;a=a.flatMap(x=>[x,x<<s,x^(x<<s)])}return a}
function parity(x){x^=x>>>8;x^=x>>>4;x&=15;return (0x6996>>>x)&1;}
const out=[];
for(let k=1;k<=4;k++){
 const A=flags(k), min=1<<k, hist={};
 for(let m=1;m<1<<(1<<k);m++){
  const w=A.reduce((s,a)=>s+parity(a&m),0);
  if(w<=2*min)hist[w]=(hist[w]||0)+1;
 }
 out.push([k,hist]);
}
return out;
})());
```
