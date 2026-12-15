# The factoring diamond in the eighth wedge, and where alternation breaks

The [archived eighth-wedge construction](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/collatz_stabilized_address_wedge_and_sliding_width_20261209.md) retains both marked input addresses; the [frieze transfer archive](https://github.com/eliottcassidy2000/math/blob/57d67e95a184de2238725c2a5723f09770bb82b6/05-knowledge/results/frieze_collatz_reset2_20261007.md) distinguishes a local determinant relation from global legal frieze moves. Here is an exact interface with bounded factoring, then a hostile check for alternating quantifiers. We did not identify a source definition for the owner shorthand MC3; this note makes no claim about that conjecture or model. It also does not prove PH noncollapse or construct an absolute shtuka.

## Exact integer tile, modular superposition

Fix odd N≥3, h=(N−1)/2. The standard marked eighth wedge has addresses 1≤a≤b≤h and output ab mod N. Negations and transpose recover the full table, including the trivial zero row separately. For every N and positive a,b use the local frieze diamond
```
       [ a  N−1 ]
       [ 1   b  ].
```
Its determinant is 1 **over the integers** iff ab=N. Over Z/N its determinant is 1 iff ab=0 mod N. Thus the complementary diagonal N−1 couples multiplication to addition by one without dividing by either address. In particular the modular diamond is unimodular even with nonunit address entries. Conversely a tile on a unit-only board can never witness a proper factor. This is a local determinant-one block, not a positive cyclic Conway–Coxeter frieze or a legal global cluster mutation.

The **first** address a with any zero in its wedge row is exactly the least prime factor of N for composite N; there is no such row for prime N. An occupied row gives gcd(a,N)>1 since b is nonzero mod N, so a is at least the least prime factor. Conversely the least prime factor p has the ordered mate N/p, with p≤N/p≤h (N odd composite), so its row is occupied. This also proves that the bounded least-factor decision is the existence of a zero in the first min(B,h) rows, **including nonunits**, with the input addresses intact. Integer equality is stricter than modular membership: for N=15, (a,b)=(5,6) belongs to the wedge and is a modular zero but the determinant over Z is 16, not 1. The true pair (3,5) has integer determinant 1. A modular zero only yields a candidate address; the exact factor follows by gcd, not by assuming the observed product equals N.

This reduction uses an implicit table. Its explicit eighth wedge has (N²−1)/8 addresses, exponential in a binary input for N. Indexing a marked cell and doing its arithmetic is polynomial; enumerating the whole wedge is not.

## The integer witness certifies both sides, even with adaptive reads

For binary N≥2 and threshold B define FACTOR to be the decision language “the least prime divisor of N is ≤B,” including N itself for prime N. To decide *proper* factoring, also require the reported prime to be strictly below N. The odd-wedge interface uses the proper version. The search problem of producing a factorization is not itself a decision language. Clearing this convention also avoids treating a missing row at prime N as evidence for N having no prime divisor.

A canonical certificate for either answer is the increasing list of primes and positive exponents whose product is N. There is only one such list. Its binary size is polynomial in log N: even a repeated-factor list has at most log₂N entries, all at most N. Multiply, compare, and test each purported prime using [AKS](https://annals.math.princeton.edu/2004/160-2/p12). Thus both FACTOR and its complement have a unique accepting witness on their respective yes inputs, if a canonical encoding is required: FACTOR ∈ UP∩coUP, in particular NP∩coNP. An oracle for the decision problem finds a factor by binary search and iterates after division, so factorization search is polynomial-time Turing reducible to that oracle. This does not give a polynomial-time algorithm for either.

More generally, **every deterministic polynomial-time verifier with an adaptive FACTOR oracle can be removed from any positive level of the Boolean polynomial hierarchy without adding an alternation.** For a fixed assignment to the quantified inputs, take the canonical factorizations of the successive queries, in their actual order, as one transcript. Reconstruct the queries from the earlier certified answers. The transcript is of polynomial size, is polynomial-time checkable, and is unique; it exists for every fixed assignment. If the last quantifier block is existential, append the transcript there and require validity and acceptance. If it is universal, append all candidate transcript strings there and require that *any valid* transcript gives acceptance. The actual valid transcript guarantees that the implication is not vacuous on rejecting assignments. Add a canonical empty transcript for no queries. Therefore Σ_k^(P,FACTOR)=Σ_k^P and Π_k^(P,FACTOR)=Π_k^P for k≥1. The inclusion in the other direction simply ignores the oracle. This is the same marked-terminal distinction as in the [rooted triangle verifier](https://github.com/eliottcassidy2000/math/blob/57d67e95a184de2238725c2a5723f09770bb82b6/05-knowledge/results/cauchy_polynomial_hierarchy_marked_tournament_verifier_20261212.md); the conventional hierarchy is described in [Stockmeyer's paper](https://doi.org/10.1016/0304-3975(76)90061-X). No separation between ordinary levels follows from adding an addressed factoring read.

## A symmetric multiplication predicate still cannot exchange quantifier ownership

A direct example on the same eighth wedge: N=5 and positive representatives {1,2}. Let P(a,b) mean that the absolute centered representative of ab is 1. Its two-by-two table is the identity, since ab is 1 or 4 on the diagonal and 2 off it. This predicate is invariant under either input negation and under transpose. The actual sentence ∃a ∀b P(a,b) is false. The naive triangular version ∃a ∀b≥a P(a,b) is true by a=2. Negation can still be quotiented separately in each input when the predicate permits it. Transpose cannot move a universally chosen address into the previous existential block without preserving its owner. Reconstruct both halves with that mark retained, or prove a same-quantifier symmetry before quotienting.

The archived [addition/multiplication dictionary](https://github.com/eliottcassidy2000/math/blob/57d67e95a184de2238725c2a5723f09770bb82b6/05-knowledge/hypotheses/HYP-9337-multiplication-addition-duality-dictionary.md) gives several exact arithmetic maps; this example isolates a condition those maps need before they can act on a Boolean alternation machine. As in the marked [matrix-halves atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md), an invertible local dictionary with retained marks does not establish a reduction after quotienting out the marks.

Replay checks the first row and modular diamond over all odd N from 3 through 201, enumerates 1,427 zero cells (1,352 have surplus product), and evaluates both quantified mod-5 statements.
```js
console.log((()=>{
let n0=0,cells=0,falseLift=0;
for(let N=3;N<=201;N+=2){
 const h=(N-1)/2, first=Array.from({length:h},(_,i)=>i+1).find(a=>a>1&&N%a===0);
 let tile;
 for(let a=1;a<=h;a++)for(let b=a;b<=h;b++)if(a*b%N===0){cells++;if(!tile)tile=a;if(a*b!==N)falseLift++;if((a*b-(N-1)-1)%N)throw Error("diamond");}
 if(tile!==first)throw Error("first zero");n0++;
}
const P=(a,b)=>{const x=a*b%5;return Math.min(x,5-x)===1};
const full=[1,2].some(a=>[1,2].every(b=>P(a,b))),tri=[1,2].some(a=>[1,2].filter(b=>a<=b).every(b=>P(a,b)));
if(full||!tri)throw Error("quantifier seam");return {n0,cells,falseLift,full,tri};
})());
```
