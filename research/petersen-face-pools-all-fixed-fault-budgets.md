# Petersen's face pools: the full once-only fixed fault budget

The [seven-read face-pool theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/f9047cf115b2de83dbcdd5abe417ce9707a18dd1/abstract-concepts/petersen-hemi-dodecahedron-seven-face-pools.md) uses the projective Petersen embedding with dual K6. This extends that same model to any number of wrong reports. Take fixed binary XOR pools, counting a pool and its complement as the same physical reading. The target is zero edge marks versus two distinct edge marks, not identifying the marked edges.

| Wrong reports allowed | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 or more |
|--:|--:|--:|--:|--:|--:|--:|--:|--:|:--|
| Minimum distinct pools | 4 | 7 | 11 | 14 | 20 | 23 | 27 | 30 | impossible |

## Why the budget jumps between three and four
Use the even-weight six-bit space, with its first five bits as coordinates. Each face pool is a linear form on that five-dimensional space; the nonzero forms are exactly the 31 different pools up to complement. Two edges exhibit every weight-two and every weight-four face vector: use two incident edges of K6 for a pair, and two disjoint edges for a quadruple. Thus the only nonzero vector not tested is the all-six vector u, represented by 31.

A fixed bank F must give each tested vector weight at least d=2t+1: precisely this separates the radius-t Hamming ball of zero from every radius-t rival ball. Its kernel is contained in {0,u}. Rank four is the case F(u)=0; then there are at most 15 distinct nonzero forms, and the image is a binary dimension-four code of minimum distance d. Rank five is the case F(u)≠0. Pick a read that is one on u and restrict to its zero hyperplane. This keeps four input dimensions, entirely avoids u, and deletes one output coordinate. Hence the dimension-four distance bound now applies to n−1.

For completeness that bound is G(d)=d+ceil(d/2)+ceil(d/4)+ceil(d/8). Puncture the support of a minimum-weight word w of weight D in any binary linear code: the kernel is exactly {0,w}, and for any other word x the smaller of x and x+w has at most floor(D/2) ones inside that support. Since its total weight is at least D, the punctured image has distance at least ceil(D/2). Repeating yields the bound, monotone in D≥d.

For d=1,3,5,7 the resulting lower bounds are 4,7,11,14. For d≥9 rank four is impossible: even all fifteen forms on the quotient give each nonzero input exactly eight ones. So an extra coordinate beyond G(d) is required, giving 20,23,27,30 at d=9,11,13,15. All 31 reads on the five-dimensional space give each nonzero vector exactly sixteen ones, so d≥17 is impossible. In particular the untested all-six vector can be collapsed only up to three faults; overcoming four forces a bank that also retains that vector.

## Explicit once-only banks
Represent forms by the mask of coefficients on the first five bits. For t≤3 lift the following four-bit masks with one fifth coefficient equal to their parity. These forms all kill u and are distinct.
- t=0: 1,2,4,8.
- t=1: 1,2,4,8,7,11,13.
- t=2: all masks 1 through 15 except 1,2,3,4.
- t=3: all masks 1 through 15 except 1.

For t≥4 use the full 31-mask bank, except for:
- t=4: 1,2,3,4,5,6,7,8,16,24,9.
- t=5: 1,2,3,4,5,6,7,8.
- t=6: 1,2,3,4.
- t=7: 1.

The deletion of 1,2,3,4 removes at most three ones because 1 XOR 2 = 3. The deletion of 1 through 7 removes at most four (a three-dimensional simplex). At t=4 the remaining four deletions remove at most three because 8 XOR 16 = 24; hence the claimed loss of at most seven from sixteen. For t=1 the listed generator is a systematic Hamming generator, or check the following replay. The replay evaluates all thirty rival words.

```js
const parity=x=>{let p=0;for(;x;x&=x-1)p^=1;return p};
const all=(n,D)=>Array.from({length:n},(_,i)=>i+1).filter(i=>!D.includes(i));
const masks=[
 [1,2,4,8],[1,2,4,8,7,11,13],all(15,[1,2,3,4]),all(15,[1]),
 all(31,[1,2,3,4,5,6,7,8,16,24,9]),all(31,[1,2,3,4,5,6,7,8]),
 all(31,[1,2,3,4]),all(31,[1])
];
masks.forEach((B,t)=>{
 if(t<4) B=B.map(x=>x|16*parity(x));
 const d=Math.min(...all(30,[]).map(x=>B.reduce((s,y)=>s+parity(x&y),0)));
 if(new Set(B).size!==B.length||d!==2*t+1) throw Error(t);
 console.log(t,B.length,d);
});
```

This is a geometric encoding threshold in the degree-two to degree-three comparison. The spherical pentagon fails even with perfect reports because all edges share a face pair. The projective Petersen case sees all thirty two-break syndromes but changes rank at the fourth lie. No rank choice here resolves the antipodal edge seam for arbitrary edge patterns: that seam already vanishes in the complete face map. This is fixed face pooling, not a feedback, literal edge-read, or Moore-existence claim.


## If complements count as separate reports

The [adaptive one-lie comparison](https://github.com/eliottcassidy2000/math/blob/8685a528c56ac4d4a350dd51709283a30d277b31/research/petersen-face-pool-one-lie-complement-feedback.md) distinguishes reading a cut once from reading a subset and its complement as two separate reports with independently assignable fault locations. In the latter convention, still **fixed**, the exact budgets are:

| Wrong reports | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| Minimum reports | 4 | 7 | 11 | 14 | 19 | 22 | 26 | 29 |

| Wrong reports | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 |
|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| Minimum reports | 35 | 38 | 42 | 45 | 51 | 54 | 58 | 61 |

Each nonzero form has two available representatives. The rank-four bank can now give at most sixteen ones to any tested word, so the rank change moves from four lies to eight. For d≤7 reuse the original banks. For 9≤d≤15, take the full 15-form quotient bank plus the smaller bank for distance d−8, using the opposite subset for each reused form. This attains G(d) because G(d)=15+G(d−8). For 17≤d≤31, take all 31 forms plus the original distinct-form bank at distance d−16, again with opposite subsets for repeats. For 17≤d≤23 this attains G(d)+1 by G(d)=30+G(d−16). For 25≤d≤31 it instead attains G(d)+2, which needs a stronger lower bound. Following the [correlated-fault analysis](https://github.com/eliottcassidy2000/math/blob/0a674dbdbbc8acaeb0d19f8deb9d998b6ab878f4/research/littlewood-petersen-face-pools-correlated-and-independent-faults.md), some form seeing u must be doubled: otherwise the sixteen forms seeing u contribute at most 16·15 ones over the thirty rivals, and the fifteen forms killing u with at most two copies contribute at most 30·16. The average rival weight is then at most 24, insufficient for d≥25. Restricting to the zero hyperplane of a doubled form seeing u deletes both coordinates and gives a dimension-four code at distance d, hence n≥G(d)+2. With both copies of every form the maximum available distance is 32, so sixteen wrong reports are impossible. Zero forms never help.

The first fixed saving from independent complementary reports is one read at four lies; at one lie their fixed cost is still seven. The six-read result at one lie requires feedback.
