# The missing-two Hamming rungs: holes obstruct, an eight-coordinate switch repairs

This closes both deficit-two cases in [Euler's one-lie windows](https://github.com/eliottcassidy2000/math/blob/6ae8c8b12bdccadf19bdc947957174ffd2b54f44/research/euler-slab-even-pools-one-lie-hamming-windows.md), using the zero-XOR formulation shared by the [signed erasure concept card](https://github.com/eliottcassidy2000/abstract-structures/blob/80f9da8de7da44b6d3cf68e94d9fd028a25784bc/concepts/curvature-and-duality/signed-odd-read-erasure-exact-roof.md). This is a fixed, one-wrong-reply theorem, not an erasure or feedback result.

Write q=2^r−1, M=2^(q−r), r≥3. For the odd slab's all-pair pools, M−2 names need exactly q+1 fixed reads to recover the name under one wrong reply. With unknown global sign, M/2−2 names likewise need q+1 for r≥4. At r=3, the signed six-name exception needs nine reads, not eight. In particular 2,046 unsigned names or 1,022 signed names each need sixteen reads.

A bank consists of named words with XOR zero. In the signed version include their complements as additional decoding words. All decoding words must have minimum distance three. For the lower bounds we even allow constant pools.

## Unsigned obstruction at the perfect length

Suppose a length-q distance-three code has M−2 words with XOR zero. Its disjoint radius-one balls leave 2(q+1) holes. If a_i words have a one in coordinate i, the covered set has (M−2)+(q−1)a_i ones in that coordinate. Consequently the number in the holes is
`q+1−(q−1)(a_i−(M−2)/2)`.
The difference in parentheses is odd because a_i is even. Since q≥7, the only possibilities in [0,2(q+1)] are 2 and 2q. Flip coordinates to make them all 2. The total Hamming weight of the distinct holes is then 2q. But there is only one word of weight zero and only q of weight one, making the total at least q+2(q+1)>2q. This proves impossibility, including for nonlinear codes.

## Signed obstruction at the perfect length

There are M−4 decoding words and 4(q+1) holes, invariant under complement. For coordinates i,j, let a_ij count unequal bits among the M/2−2 named representatives. This is even, and the decoding code has 2a_ij unequal pairs at these coordinates. Each radius-one ball contains two disagreements plus (q−3) times its center's disagreement bit. The hole disagreement count is therefore
`2(q+1)−2(q−3)(a_ij−(M/2−2)/2)`.
The parenthetic term is odd, so the only counts in range for q≥7 are 8 and 4(q+1)−8.

The majority relations must be consistent: an inconsistent triangle of relative bits would force each hole to violate at least one of its three majority relations, but all three minority sets together contain at most 24 words, fewer than 4(q+1). By flipping coordinates make every relative majority relation equality. Choose the lighter word from each antipodal hole pair, giving 2q+2 distinct representatives of weights d≤(q−1)/2. The sum of d(q−d) over them is exactly 4 binom(q,2), since each pair of coordinates disagrees in four of the representatives. Yet there can be at most one representative of weight zero and q of weight one, and the rest contribute at least 2(q−2) apiece. This lower bound q(q−1)+2(q+1)(q−2) exceeds 4 binom(q,2). This is the signed obstruction without a linearity hypothesis.

## One extra coordinate suffices via a local switch

Use the extended Hamming code at length Q=q+1, indexed by the r-bit vectors, with constraints even weight and vector sum of the support zero. It has size M, distance four, and contains the all-ones vector. Each odd word has exactly one even code neighbor at distance one: its support sum names the required bit to flip. On a coordinate 3-flat indexed by 0,...,7, write eight-bit words as integers with coordinate 0 the least-significant bit. Delete the six codewords
`0, 15, 51, 85, 105, 150`
and add
`50, 87, 109, 158`.
The added words flip bits 0,1,2,3 of the last four deleted words respectively. They are pairwise at distance at least four, and because their unique nearest even code neighbors were deleted, they are at least distance three from every retained word. The flip mask 15 cancels the XOR of the other two deleted words, so the switch has total XOR zero. The unchanged parent code also has XOR zero.

For signed Q≥16, first pick the representative subspace of the extended code whose bit at one coordinate outside this flat is zero. It has size M/2 and XOR zero. Make the same switch on these representatives and its complement on their partners. Added words are inside the eight-coordinate flat, so cross-complement distances between added words are at least Q−8≥8; mixed old/new distances follow from the unique even neighbor property. This leaves M/2−2 representatives of XOR zero. For unsigned Q=8, all columns are nonconstant since each originally had eight occurrences of each bit. For larger Q, untouched parent words ensure the analogous nonconstant property in the unsigned case; in the signed case even flips of representative signs remove any constant column (at most two sign patterns per column produce a constant, among 2^(n−1) possible even flip patterns). As in Euler's note there are at least 2^(n/2−2) physical copies of each nonempty proper even pool, more than Q in these constructions.

## The six-name signed seam

At Q=8 the quotient obstruction below is exhaustive: translate the representative set to contain 0, then independently complement representatives so the top bit vanishes. For six names the projected XOR still has to be zero, so the sixth word equals the XOR of the first five. Inspect just increasing lists with distance between 3 and Q−3. The following also checks the Q=9 witness, whose nine row masks are distinct, nonempty, even, and proper.

~~~js
const pc = x => x ? 1 + pc(x & (x-1)) : 0;
function feasible(q) {
  const H=2**(q-1), ok=(a,b)=>pc(a^b)>=3 && pc(a^b)<=q-3;
  function rec(A,x) {
    const last=A.at(-1);
    if(A.length===5) return x>last && x<H && A.every(a=>ok(a,x));
    for(let b=last+1;b<H;b++)
      if(A.every(a=>ok(a,b)) && rec([...A,b],x^b)) return true;
    return false;
  }
  return rec([0],0);
}
if(feasible(8)) throw Error("unexpected eight-read bank");
const B=[256,263,25,98,168,212];
if(B.reduce((a,b)=>a^b,0)) throw Error("not physical");
const masks=Array.from({length:9},(_,j)=>B.reduce((s,b,i)=>s|(((b>>j)&1)<<i),0));
if(new Set(masks).size!==9 || masks.some(x=>!x||x===63||pc(x)%2)) throw Error("pools");
if(B.some((a,i)=>B.slice(i+1).some(b=>pc(a^b)<3||pc(a^b)>6))) throw Error("distance");
~~~
