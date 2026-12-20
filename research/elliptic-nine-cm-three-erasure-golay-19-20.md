# Three-erasure nine-CM bank: only 19 or 20 lanes remain possible

Improve [Euler's 18–25 window](https://github.com/eliottcassidy2000/math/blob/53a29aa43054a9b918a53cf03a2319315203f3fc/research/euler-elliptic-nine-cm-three-erasure-cut-bank.md) on both sides. A shortened and punctured binary Golay code gives **20 lanes**, while an exact nine-point design reduction rules out **18**. The 19-lane case is not settled here. This concerns cofinite exact traces and three erased whole lanes, not a finite rank test.

## Twenty lanes via Golay

Write C for the binary row code of the nine CM characters. After removing the support T of a named CM row, its projected code must have dimension eight and minimum weight at least four; equivalently every word except 0 and 1_T has at least four ones outside T. The full code must also have minimum weight at least four. These are exactly the post-erasure stabilizer and full-span tests.

Take the extended binary Golay code in coefficient order: generate the cyclic length-23 code with x^11+x^9+x^7+x^6+x^5+x+1 and append the parity coordinate at bit 23. Shorten at bits 0,1,2 and puncture bit 3. This gives a dimension-nine length-20 code of minimum weight seven, spanned by the following nine weight-seven rows (hexadecimal masks in the original bit positions):

    805710  f920  10b70  8241e0  52690  ab410  159110  2a2940  d40580

The generator can be checked without relying on any classification: XOR its 12 shifts for all 4096 messages, append parity, filter the three bits to zero, and erase bit 3. Before shortening the weight counts at 0,8,12,16,24 are 1,759,2576,759,1. Afterwards the nine masks are independent, generate all 512 words, and each has weight seven. If a word has only three or fewer ones outside a named support T, adding 1_T if necessary leaves at most three inside T, hence weight at most six. The resulting word must be zero. Thus all nine projections have distance at least four. The lane labels, computed by columns with the first CM character the low bit, are distinct and nonzero:

    117 14 140 280 463 21 305 134 99 178 11 98 84 168 336 160 320 128 256 265

## Why eighteen is impossible

Let n=18, so the check space H has dimension nine. Each named row support T of weight w is a circuit by [the circuit-flat criterion](https://github.com/eliottcassidy2000/math/blob/bec2fa277ec638d6771fa8de3322e9f9ef90569c/research/elliptic-nine-cm-thirteen-erasure-lanes.md) even before erasures. Modulo its check span of dimension w−1, the outside columns are a sum-free set of distinct nonzero vectors, because no one, two or three can sum to zero. In a binary space of dimension d their number is at most 2^(d−1): translate by one member to get a disjoint set of the same size. Thus 18−w≤2^(9−w), forcing w≤5 (visibility requires 18−w≥8). Full code distance gives w≥4.

If any k rows have weight four, their supports are disjoint from all other rows, because any other named row must leave at least four ones outside each other support. The remaining 9−k rows of weight five have pairwise intersections at most one and use at most 18−4k sites. For k=1,2,3, balancing the site degrees gives lower bounds 38,45,60 on the sum of binom(degree,2), already above binom(9−k,2). For k≥4 there is no space. Hence every row has weight five. Now the incidence total is 45 over 18 sites; the same convexity argument gives 36 as a lower bound, and 36 is also the maximum number of row pairs. Equality forces nine sites of degree two, nine of degree three, and every row pair intersecting exactly once.

Each row meets three triple sites and two pair sites (five sites and eight pair incidences). Therefore the pair sites form a 2-regular simple graph on nine named rows. The triple sites are a triangle decomposition of its complement. Up to renaming the pair graph has cycle lengths 9; 6+3; 5+4; or 3+3+3. Use a canonical consecutive labeling for each cycle type. The finite replay below gives 2,6,0,12 decompositions respectively. The latter nonempty types have rank below nine; both 9-cycle completions already fail the named-row 0 projection at selector 62 (they have weight two outside row 0). A smaller sufficient bank could be enlarged to 18 by adding unused lanes, so this excludes all sizes below 19 too.

### Replay of the design reduction

```js
for (const lengths of [[9],[6,3],[5,4],[3,3,3]]) {
  let P=[], a=0;
  for (const n of lengths) {
    for (let i=0;i<n;i++) P.push((1<<(a+i))|(1<<(a+(i+1)%n)));
    a+=n;
  }
  let E=[];
  for (let i=0;i<9;i++) for(let j=i+1;j<9;j++) {
    let e=(1<<i)|(1<<j); if (!P.includes(e)) E.push(e);
  }
  const J=E.map(()=>[]);
  for(let i=0;i<9;i++) for(let j=i+1;j<9;j++) for(let k=j+1;k<9;k++){
    let b=1<<i,c=1<<j,d=1<<k,L=[b|c,b|d,c|d].map(e=>E.indexOf(e));
    if (L.some(x=>x<0)) continue;
    let M=L.reduce((z,x)=>z|(1<<x),0);
    for (const l of L) J[l].push([M,b|c|d]);
  }
  const par=x=>{let r=0;while(x){r^=1;x&=x-1;}return r};
  let total=0, rank9=0, good=0;
  function visit(M,T) {
    if(M){
      let i=31-Math.clz32(M&-M);
      for(const [s,t] of J[i]) if((M&s)===s) visit(M^s,[...T,t]);
      return;
    }
    total++; let C=[...P,...T];
    if (Array.from({length:511},(_,j)=>j+1).some(x=>!C.some(c=>par(c&x)))) return;
    rank9++;
    for(let i=0;i<9;i++) for(let x=1;x<512;x++) if(x!==(1<<i))
      if(C.filter(c=>!(c&(1<<i))&&par(c&x)).length<4) return;
    good++;
  }
  visit((1<<E.length)-1,[]);
  console.log(lengths,total,rank9,good);
}
```

This uses [Shannon's affine-plane two-erasure design](https://github.com/eliottcassidy2000/math/blob/e39b351425036b5448fe0de39c423c1eb3dc76b8/research/shannon-elliptic-two-erasure-sharp-affine-plane-16.md), the projective check-complement test above, and the Golay register as an alternate design: the global minimum distance and a named support size replace all nine conditional searches.

## Structure forced at nineteen

Gauss independently obtained the [same 19–20 interval](https://github.com/eliottcassidy2000/math/blob/08466a9782c504cd090484ca8f5175e06179e9f0/research/gauss-elliptic-three-erasures-nineteen-twenty-bracket.md). At length 19, the following eliminates the weight-four rows entirely and imposes a linear constraint on every weight-six row.

The same check quotient bound forces w≤6. If there is a weight-four row it is disjoint from every other named row. Delete that row and its four private coordinates. The remaining eight rows on 15 sites must still satisfy every projection distance condition: restrict words to the span of the retained basis, which vanishes on the four deleted sites. The obstruction can be read directly from the circuit bound at length 15/rank 8: each remaining support has size w≥4; its outside set has size 15−w and quotient dimension 8−w, hence at most 2^(7−w) members. Rank and erasures require 15−w≥10, so w=4 or 5, for which the cap is at most eight. Thus only weights five and six remain in any 19-lane bank.

For a weight-six row r, the 13 outside points are sum-free in a five-dimensional binary quotient. They must lie in one affine hyperplane not containing zero. For completeness, let f be their indicator on the 32-point group, with unnormalized Walsh coefficients. The no-triple identity is sum_chi fhat(chi)^3=0 and Parseval gives sum_{chi≠1} fhat(chi)^2=32·13−13². It follows that some nontrivial coefficient is at most −13²/(32−13)<−8. Its negative coset contains at least 11 points (the coefficient is odd). If the positive hyperplane contained a member of the set, translation by that member would give two disjoint sets of size at least 11 in a 16-point coset, impossible.

Pull the coset's defining functional back to the check space. It gives exactly the complement word 1+r in C^⊥. In particular, **each weight-six support meets each weight-five support in exactly one position**, and any two distinct weight-six supports meet in zero or two positions: the outside intersection count is even and must be at least four. If all nine rows have weight six, the row code is self-orthogonal. More generally all differences of two weight-six rows lie in the hull C∩C^⊥. This gives a linear filter for the remaining 19-lane question, not an exclusion.

### All-six is impossible

If every named row has weight six, C is even and self-orthogonal. It has no word of weight four: that word would have to lie completely outside each named support by the outside-distance test, hence be zero. Its distance is therefore at least six. Also a 19-lane bank has no zero column, since deleting an identity lane would give the already-excluded length 18.

Append a zero coordinate to C and adjoin the all-ones word of length 20. The resulting D is self-dual (dimension ten and self-orthogonal) and has no word of weight two: such a word would have to contain the appended coordinate, and then its other coordinate would be zero on all of C by orthogonality. Every weight-four word of D would have to contain the appended coordinate, and **there can be at most one**: two such words have even intersection and must intersect in two positions, so their sum is a weight-four word not containing the appended coordinate.

But a binary self-dual length-20 code without weight two has at least five weight-four words. Here is a short enumerator proof. Write x,y,z for the counts of weights 4,6,8. Complement symmetry holds since D contains the all-ones word. The length-20 binary MacWilliams identities in degrees two and four give y=90−2x and z=255−x. In detail, if w counts weight ten, 2+2x+2y+2z+w=1024, the degree-two identity is 380+124x+44y−4z−10w=0, and the degree-four identity is 9690+474x−166y−38z+45w=1024x. For x≤1 we have y>0, so the doubly-even subcode D₀ has index two (weight mod four is linear after division by two on a self-orthogonal binary code). Applying the degree-two identity to D₀, whose weights are 0,4,8,12,16,20, gives A₂(D₀^⊥)=(380+124x−4z)/512=(x−5)/4, impossible for x≤1. The same argument gives the advertised lower bound for x<5. This contradiction shows **a 19-lane solution must contain at least one weight-five CM row**, and if it also uses weight six, the odd-even supports must meet exactly once.
