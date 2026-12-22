# Multi-apex Ferrers detour: sharp worst-case expectation, degree-nine maximum, and weighted reduction

Extends [the exact multi-apex star Ferrers geodesic](https://github.com/eliottcassidy2000/math/commit/2ddd97aecf9239d9a28f299d74917b55d4534bd7). For a k-by-m binary peripheral spoke matrix M, its unweighted Ferrers edit F(M) is the fewest bit changes making its row zero-sets nested. The corresponding legal geodesic in the multi-apex star has length m+k+2F(M). These are exact cost facts for that graph model, not unrestricted Erdős #151.

## Sharp universal bound, reflected lattice paths
Let a column contain r ones. Under a uniformly random row order, encode the column by the +-1 walk S_j (1 is +1) with S_0=0. The best nonincreasing threshold costs r-max_j S_j. For r<=floor(k/2), reflection of the path after its first visit to height h shows
  Pr(max S_j >= h) = binom(k,r-h)/binom(k,r), 1<=h<=r.
Indeed the reflected endpoint is 2h-(2r-k), so the number of up steps becomes k-r+h. Therefore the mean threshold edit cost is
  g_k(r)=r-[sum_{j=0}^{r-1} binom(k,j)]/binom(k,r).
For r>k/2, use complement and reverse row order. The function on the lower half is increasing: write S=sum_{j<r} binom(k,j), C=binom(k,r), C'=binom(k,r+1). Then g(r+1)-g(r)=(1-C/C')(1+S/C)>=0.
At balance,
  g_max(k)=(k+1)/2 - 2^(k-1)/binom(k,floor(k/2)).
Averaging over the SAME random row ordering in every column, followed by optimal independent thresholds, gives
  F(M)<=floor(m g_max(k)).
By transposition also F(M)<=floor(k g_max(m)); nesting rows is equivalent to nesting columns. This uses exact correlated row order, not independent optimization over row orders of individual columns. The bound is sharp whenever m is a multiple of binom(k,floor(k/2)): take every balanced column exactly the same number of times. Every row order permutes the balanced columns, hence achieves exactly the mean. As k grows the maximum per-column cost is k/2 +1/2 - sqrt(pi*k/8)+O(k^(-1/2)) from the central binomial coefficient. This is a precise finite-to-continuous boundary correction, not a claim about Rule30.

## Physical degree-nine maximum: exactly 19 legal flips
At star hub degree at most 9, k+m<=9. By symmetry assume k<=m. k=1 costs no edit; k=2 has g_max=1/2, giving at most 3 edits for m<=7; k=3 has g_max=2/3, giving at most 4 for m<=6; k=4 has g_max=7/6, giving at most 5 for m<=5. Thus the total legal distance never exceeds 9+2*5=19.

This is attained by the 4-by-5 matrix whose column masks are 3,5,6,9,10 (bits indexed from 0). The pairs (5,10),(6,9) are complementary balanced columns. On four rows, a balanced column and its complement together cost 4-range(S), at least 2; if the column alternates, the cost is 3. The remaining column 3 costs at least 1 unless the first two rows are exactly its two 1-sites. In the latter case exactly one of columns 5 and 6 alternates, however the first two and last two rows are ordered; one complementary pair then costs 3. Hence edit cost>=5, matching the upper.

Independent exact exhaustive column multiset check (constant columns never cost, repeated columns allowed): for k=2 and m=1..7 maxima 0,1,1,2,2,3,3; k=3 and m=1..6 maxima 0,1,2,2,3,4; k=4 and m=1..5 maxima 0,2,2,4,5. The largest enumerations had 8,462,8568 multisets respectively. In k=3,m=6 the maximizing masks are 1,1,2,2,4,4. The degree-nine physical maximum is attained by 10 total vertices (hub, five leaves, four apices), leaf degree5 and each apex degree6, K4-free.

## 8-by-8: exact witness distance 19; bound 21
The uniform balanced bound gives F<=floor(8*(187/70))=21. A deterministic finite search found column masks
  [209,60,27,99,85,166,204,170]
corresponding to rows
  10111000
  00110101
  01001110
  01100011
  11101000
  01010101
  10011010
  10000111
Each row and column has weight 4. Exhaust all 40320 row orders, minimizing thresholds independently, giving exact distribution of total edits:
  19:1328; 20:6912; 21:13680; 22:12928; 23:4816; 24:640; 25:16.
Hence this actual 64-bit matrix has exact edit cost 19, attained by row order (0,1,3,2,5,7,6,4). Its star geodesic is 16+38=54, not 19. General 8-by-8 worst case lies 19..21; the heuristic discovery of this witness does not prove a global maximum. The star is larger than the physical degree-nine limit. Replay:
```js
const c=[209,60,27,99,85,166,204,170],pc=Array.from({length:256},(_,i)=>i.toString(2).split("1").length-1),hist={};let best=64;
function go(a,m){if(a.length===8){let b=0,P=[0];for(let i of a){b|=1<<i;P.push(b);}let s=c.reduce((q,x)=>q+Math.min(...P.map(y=>pc[x^y])),0);hist[s]=(hist[s]||0)+1;best=Math.min(best,s);return;}for(let i=0;i<8;i++)if(!(m>>i&1)){a.push(i);go(a,m|1<<i);a.pop();}}go([],0);
if(best!==19||hist[19]!==1328)throw Error("8x8");
```

## Arbitrary directed feedback-arc problems embed in weighted star synchronization
For each directed arc i->j of a desired finite precedence graph, take one column, put 1 at row i, 0 at row j, and give weight w_ij to those two entries and zero to every other entry. In a fixed row order its optimal edit is 0 if i precedes j and w_ij otherwise. Summing gives exactly minimum weighted feedback-arc-set cost. If all entry weights must be strictly positive integer, multiply the endpoint weights by M>km and give every other entry weight 1. Then the optimum divided by M and rounded down recovers the original integer weighted FAS, since the nuisance total is <M. Thus an acyclic underlying star can encode arbitrary weighted directed ordering frustration even without a base cycle. This is a direct reduction, separate from the physical bounded-degree model or the original polynomial hierarchy conjecture.

Three historical mechanisms: [nested Gilbreath lifetime Ferrers certificate](https://github.com/eliottcassidy2000/abstract-structures/commit/9795022278ca2c678c2a54f8e4fc3aac64b4da74) likewise separates ordering from weights; [Chan–Pak Ferrers threshold communication rank-sum](https://github.com/eliottcassidy2000/abstract-structures/commit/d6b3a45a7d4606282b94acbbf75f34b294955e87) keeps the actual threshold rather than merely binary outputs; [Ferrers-to-Smith residue tree](https://github.com/eliottcassidy2000/abstract-structures/commit/8e8ec732c10e5b6714c33686cff53f60ac8d3898) optimizes named rows, not marginal valuations. The reflected walk maximum here prices the precise loss from forcing arbitrary binary columns into a single coherent staircase. No proof of Chan–Pak, Collatz, Rule30 or #151 follows.
