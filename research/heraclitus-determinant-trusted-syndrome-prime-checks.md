# Trustworthy determinant constraints save one fresh prime under two lies

In the [native determinant-flag model](https://github.com/eliottcassidy2000/math/blob/fc1397a3d0058a35323e76e4df240c6644da26f1/research/split-witt-determinant-two-lies-flagged-erasures.md), the native readings are the sign and finitely many valuation parities. Additional prime queries can realize arbitrary binary parity rows, at fresh primes, by quadratic reciprocity, CRT and the theorem on primes in progressions (as in [the original squareclass fault-check proof](https://github.com/eliottcassidy2000/absolute-shtuka/blob/414ca985a365402b3a62c7be2efa7a6de9fafb9d/sources/split-witt-determinant-squareclass-optimal-fault-checks.md)). Suppose exact geometric compatibility makes the admissible native vectors a known nonempty affine binary space Hz=b. This is a **promise**, not an extra fallible report.

For one wrong report anywhere, there is an exact per-syndrome formula and no worst-case feedback advantage. For two lies on eight native bits with the single trustworthy even-parity constraint, the exact extra budgets are **six adaptive and seven fixed linear** instead of seven and eight. Both cases concern the determinant class alone.

## One lie: the column multiplicities are the budget

Write n_s for the number of columns of H equal to s. After receiving y, the observed syndrome is s=Hy−b. For s≠0, exactly one native flag must already be wrong. There are n_s possible positions, and all later reports are truthful. Precisely ⌈log₂ n_s⌉ fresh parities suffice and are necessary for each possible nonzero s: designate distinct code labels on those positions. If n_s=0 this transcript is impossible.

At syndrome zero, the possibilities are y itself or y+e_i for a zero column i. Only y may still spend a lie. With e queries, even an adaptive protocol padded to length e must admit e+1 distinct continuations for the honest-native candidate y (place the sole lie at any of the e query steps), plus one for each zero column. Two such continuations cannot be identical across candidates. Thus 2^e≥e+1+n_0. Conversely label the zero positions by distinct e-bit strings of weight ≥2; the honest-native candidate then has the zero string with at most one flipped output, and every other candidate returns its exact assigned label after subtracting the answers predicted by y. The labels for all syndromes can coexist in a single fixed bank by using them as its columns, reusing labels across distinct syndromes. Hence the worst-case bound is the maximum of these per-syndrome requirements. In particular for a single trusted even-parity constraint there are no zero columns and all n native positions have the same nonzero column: the cost is ⌈log₂ n⌉ rather than the unconstrained Hamming-check bound.

More generally if n≥r and one can design r independent trusted binary constraints on n flags, the fewest extra checks is the least e with 2^(r+e)≥n+e+1. Necessity is the sum of column capacities (2^e for each nonzero syndrome and 2^e−e−1 for zero). For sufficiency fill those capacities while reserving a coordinate at each of r independent nonzero syndromes to achieve rank r. This equality counts exact constraints, not fallible parity reports.

## Two lies, eight native flags constrained to have even parity

If y is odd, exactly one native lie was spent. The eight possible single-bit corrections can be labeled by [0,7,25,30,42,45,51,52], read as six-bit words. These are the kernel of the three-row check whose columns are the binary representations of 1,…,6, so their distance is at least three. Six later parities correct the remaining lie. Five are impossible here even with feedback: the eight candidates each need six transcripts allowing no later lie or one later lie, and 48>2^5.

If y is even, write the hidden correction as the zero vector (still allowed two lies) or one of 28 weight-two vectors (no remaining lies). The following binary tree gives the parity masks, after subtracting y's predicted answers, branching 0 then 1. A null leaf needs no queries. The same physical parity can be queried again after a different response, using a **different** auxiliary prime.

```js
const T=[15,[51,[21,[64,null,[64,null,[64,null,null]]],[5,[16,null,[16,null,null]],[1,[4,null,null],null]]],[19,[32,null,[32,null,[64,null,null]]],[3,[16,null,[64,null,null]],[1,[4,null,null],[4,null,null]]]]],[23,[9,[6,null,[2,[4,null,null],null]],[8,[1,null,null],[32,[64,null,null],null]]],[3,[4,[8,null,null],[32,[64,null,null],null]],[1,[32,[64,null,null],null],[32,[64,null,null],null]]]]];
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
let leaves=0;
function check(T,C,d=0){
  if(!T){if(C.length>1 || d>6)throw Error("leaf");leaves++;return;}
  const [m,L,R]=T;
  for(const [b,U] of [[0,L],[1,R]])
    check(U,C.map(([x,e])=>[x,e-Number((pop(x&m)&1)!==b)])
             .filter(([,e])=>e>=0),d+1);
}
check(T,Array.from({length:256},(_,i)=>i).filter(x=>pop(x)===0||pop(x)===2)
                                      .map(x=>[x,2-pop(x)]));
if(leaves!==41)throw Error(leaves);
```

Thus six are enough and necessary adaptively. In the odd branch, read each bit of the six-bit label by a native parity whose coefficient at coordinate i is the corresponding bit of label i. This is permitted because the corrections are individual coordinate vectors.

For fixed linear queries, seven masks [54,106,210,172,84,152,224] give a systematic code of distance five on the even native subspace. Equivalently the seven-bit labels of the eight flag positions are [0,7,25,42,53,75,86,108]; their pair differences have weight ≥3 and no four distinct labels XOR to zero. Weight-two native differences thus gain at least three, weight-four differences gain at least one, and larger native differences suffice by themselves. Six extra fixed checks would give a binary length-14 dimension-7 code of distance at least five. Puncture the support of a minimum weight word of weight w. The residual has dimension six and distance at least ceil(w/2), because the weights of a word and its translate by the chosen word sum to w plus twice the residual weight. Its length is at most 9, so its radius-one Hamming balls cannot fit: 64·(L+1)>2^L for L≤9. This rules out six or fewer fixed checks.

## Arithmetic instances are real, but the promise has to come from somewhere

For the even eight-flag example take bracket N=3 and allowed ramification primes {5,11,17,23,29,41,47}. Each is nonsquare modulo 3, as is the sign −1. The [two-fixed-line square-unit test](https://github.com/eliottcassidy2000/math/blob/47a5fe512632362c9e0b7162437e4bb3b88a2beb/research/heraclitus-witt-two-fixed-lines-squareclass-height.md) forces and realizes exactly the even subspace. This supplies the trusted constraint if one already knows that the two marked lines are fixed by a carrier invertible modulo 3.

In fact every binary check matrix H occurs for suitable rational lines and allowed support. Use a bracket equal to the product of distinct odd primes q_j. Choose each q_j mod 4 to get the desired bit for the sign column. Then choose the allowed primes p_i by CRT in nonzero square or nonsquare classes modulo the q_j, according to their prescribed columns; Dirichlet supplies distinct primes in those progressions. All support primes are coprime to the bracket. Squares modulo this squarefree bracket are exactly the imposed row tests. For example q_j=(3,5,7) and support primes (11,37,23,19,13,17,41), together with the sign, give columns 1,2,3,4,6,7,5,5 when written as three-bit masks. Hence **one** fresh prime suffices for one lie, instead of four without compatibility. The mechanism is column multiplicity, not an assumption that geometry supplies arbitrary trusted bits for an already fixed bank. Neither budget repairs prescribed frames or produces cross-prime gluing.
