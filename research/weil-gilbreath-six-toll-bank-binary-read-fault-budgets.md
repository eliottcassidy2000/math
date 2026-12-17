# Error and erasure budgets for the six-toll Gilbreath certificate

The [five-million exact repair result](https://github.com/eliottcassidy2000/math/blob/75de9cb35e02255a76257af47e48761fa2683f4f/research/gilbreath-five-bit-six-reads-through-five-million.md) gives five compulsory full tolls and a final choice of two. All seven named values are between 32 and 63. In this finite report model, attach a flag to the sixth binary digit of each of those tolls; all seven flags equal 1 on the actual tape. Restoring that bit is exactly the same physical repair as reading the full toll at each named cell. Other low five-bit reports are assumed trusted.

Consider queries that return XORs of chosen flags. A fault is an erased or wrong answer to a query, not a changed prime or an adversarial change to the underlying triangle. The certificate must distinguish the actual all-one flag vector from *every* bad candidate flag assignment, meaning an assignment that does not enable a certifying bank. The source's compulsory paths, final two-cell clause, and sufficiency replays give exactly the Boolean certificate predicate
```
x_1 = ... = x_5 = 1    and    (x_6 or x_7) = 1.
```
The underlying finite computation is inherited, not rerun here. This is a compilation of its certificate, not an all-prime result or a proposal to infer any of these named bits from raw residues.

## Sharp arbitrary-XOR budgets

To survive w wrong replies and e erasures, set d=2w+e+1. The shortest bank length is exactly the shortest length of a binary **linear** code of dimension six and minimum distance ≥d. In particular:
```
required d       1   2   3   4
number of reads  6   7  10  11
```
The distance-three case is one wrong reply; distance four is one wrong reply plus one erasure, or three erasures.

For the lower bound, work with differences from the all-one flags. Restrict the difference space to the six-dimensional subspace where the last two difference bits are equal. Every nonzero vector in this subspace is bad: either it toggles a compulsory flag, or it toggles both alternatives. Thus the restricted response map is a six-dimensional linear code whose distinct responses are at least d apart. Two codewords with distance ≤2w+e can be made consistent with the same received word by first erasing up to e disagreements and then dividing the remaining changes between the codewords. Conversely, ignore one alternative flag and encode the five compulsory ones plus the other alternative using any such code. Every genuinely bad candidate changes the chosen message, so it cannot be mistaken for the actual all-one vector.

The table uses a systematic six-bit read, a single parity extension, a shortened Hamming code, and its parity extension. For the third entry a parity-check matrix can use the ten nonzero four-bit columns labeled 1,…,10, giving a dimension-six kernel with distance at least three. The radius-one sphere bound excludes length nine for 64 words: 64(1+9)>2^9. A length-ten code of distance four would puncture to length nine and distance at least three; extending the length-ten Hamming construction by overall parity gives length eleven.

## If a query may use at most two flags

A one-flag query is an edge to a ground of known value zero. A two-flag query is an edge between its two flags, and the response weight on a difference pattern is the size of its cut. Contract the alternative pair, since the six-dimensional restriction identifies their difference bits. On the resulting seven vertices, every nontrivial cut must have size at least d. Conversely any graph with this cut property gives a bank by choosing a single alternative flag to stand for the contracted vertex.

For d=1 the sharp count is six (a tree). For every d≥2 allowing repeated graph edges, the exact count is ceil(7d/2). The lower bound is the sum of the seven singleton cut sizes, divided by two. For even d use d/2 copies of the seven-cycle. For odd d≥3 take a seven-cycle plus chords (0,2),(0,3),(1,5),(4,6), and add (d−3)/2 copies of the cycle. The 11-edge graph has minimum cut three, as verified below. These give seven reads for one erasure and eleven for one wrong reply, using at most two flags per query and **no repeats** in these two cases. The arbitrary-XOR bank saves one read at distance three.

The ideas are [guarded physical cuts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md), [sparse exception charging](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/sparse-exception-charging/README.md) (the six-read certificate includes a final disjunction), and [pivot budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/adaptive-pivot-charging/README.md) (force the dimension on a marked subspace rather than assume that all seven flags must be decoded).

## Small exact replay
```js
const E=Array.from({length:7},(_,i)=>[i,(i+1)%7]).concat([[0,2],[0,3],[1,5],[4,6]]);
let cut=99;
for(let s=1;s<64;s++)cut=Math.min(cut,E.reduce((n,[i,j])=>n+(((s>>i)^(s>>j))&1),0));
if(cut!==3)throw Error("graph cut");
let n=0,d=99,de=99;
for(let z=0;z<1024;z++){
 let v=0,w=0;for(let i=0;i<10;i++)if(z>>i&1){v^=i+1;w++;}
 if(!v){n++;if(w){d=Math.min(d,w);de=Math.min(de,w+(w%2));}}
}
if(n!==64||d!==3||de!==4)throw Error("Hamming check");
```
