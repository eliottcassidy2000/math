# Binary apex alone needs the full dyadic search after the natural cycle

[Shannon's exponential bridge ledger](https://github.com/eliottcassidy2000/math/blob/068c0012377535c6062feb6e72160ce6fcc1980e/research/shannon-interval-adaptive-one-lie-exponential-bridge-ledger.md) determines adaptive height reconstruction; [Neményi's common anchor](https://github.com/eliottcassidy2000/math/blob/5d5d326fbe56076aeba27fd75c599c0948c8059f/research/nemenyi-gilbreath-adaptive-zero-test-common-anchor.md) addresses the clean binary decision. Here the no-trusted-span observer is required to start with the natural Hamilton cycle on prefix sites: read each of L adjacent half-gaps and then the whole span. The subsequent interval choices are adaptive, no physical rereads, one arbitrary lie. The output is just zero versus positive apex, not full height.

**Theorem.** For L=2^k-1, k>=2, this fixed first stage requires exactly k additional reads in the worst case, even for the binary apex test on unrestricted positive integral tapes. Hence its optimal total is 2^k+k, the same as full reconstruction.

Take any positive baseline c and the first-stage transcript (c,...,c; Lc+1). There are L+1 candidates: the uniform tape g (span read lied), and g+e_j for 0<=j<L (the j-th adjacent read lied; span true). Each admits exactly one bad report, so all later reads are noiseless on this fiber. The uniform tape has zero apex. Subtract the common c from g+e_j; after the first fold the tape stays binary, and absolute differences coincide with XOR. Its apex equals binom(L-1,j) mod2. Since L-1=2^k-2 has binary digits 111...110, Lucas gives positivity exactly when j is even. Thus the L single-gap candidates, followed by the uniform candidate, have a perfectly alternating binary target around the cycle of n=L+1=2^k possible wrong edges.

Each subsequent physical interval sum is either its baseline or baseline+1, depending on whether the candidate index lies in a consecutive interval of gap indices. In the circular candidate list (including uniform candidate at the span edge), this is a contiguous arc. In any subset still compatible with earlier replies, the induced circular ordering remains; a query splits it into two contiguous arcs in that induced ordering. Let T be the number of target color transitions in the circular list. At a query, the two old boundaries being removed account for at most two transitions; closing up both daughter lists can add transitions but cannot remove more. Therefore
```
T(parent) <= T(child0)+T(child1)+2.
```
A leaf that decides the binary target has T=0. Initially T=n=2^k. A decision tree with worst depth q has at most 2^q-1 internal nodes, whence n<=2(2^q-1), or q>=k. This proof even allows physical rereads, so is valid under their prohibition. The usual interval-chord binary search over the cycle gives k additional reads for full height reconstruction, hence for zero-test [the earlier cycle law](https://github.com/eliottcassidy2000/math/blob/f611e3de72ebe71e3f2b184c9cf46b38f9a5c627/research/hadamard-gilbreath-binary-shore-cycle-one-lie-exact.md). In a consistent first-stage transcript all heights are already known; in an inconsistent one the single lie is exhausted.

**Trusted span variant.** Start with L adjacent reports all c and true free span Lc-1, c>=2. Candidate tapes g-e_j have one wrong adjacent report; the same Lucas pattern holds (alternating along the line, one repeated color when closed). For L=2^k-1 there are L-1 circular color transitions, so q>=k-1 further reads by the same invariant. This is a lower bound; the full-height upper bound is k reads, and a one-read gap may remain. The theorem concerns a prescribed initial natural cycle, not the optimal fully adaptive policy of Shannon.

**Arithmetic qualification.** Given any finite set of residue moduli, scale the c and the single spikes by a common B divisible by the moduli and all primes <=L+1. Then all tapes have identical ordered residue reports and still alternate in zero status. Apply the [Dickson guard construction](https://github.com/eliottcassidy2000/math/blob/6edeeb35c45d610f3557a3d0395f2e41852d7443/research/hadamard-gilbreath-every-cut-zero-versus-nonzero-dickson.md) to each tape to realize arbitrary late consecutive-prime windows, conditionally. Thus the restricted-cycle lower bound transfers to actual prime windows under Dickson, without assuming any full-height lower bound. An unconditional finite-prime version would require literal windows for the whole one-lie fiber, not just individual cuts.

This is a direct Rule-90/Gilbreath mechanism: the Pascal parity word forces the amount of adaptive information despite the target being a single bit.

## Replay
```js
const apex=g=>{while(g.length>1)g=g.slice(1).map((x,i)=>Math.abs(x-g[i]));return g[0]};
for(let k=2;k<=8;k++){
 let L=2**k-1,colors=[];
 for(let j=0;j<L;j++){let g=Array(L).fill(2);g[j]++;colors.push(apex(g));}
 colors.push(0);
 if(colors.some((v,i)=>v!==1-(i%2)))throw Error("Lucas");
 let T=colors.filter((v,i)=>v!==colors[(i+1)%colors.length]).length;
 if(T!==2**k||Math.ceil(Math.log2(T/2+1))!==k)throw Error("transition");
}
```

## Trusted-span sharpening: no physical reread forces k, not k-1
For the trusted-span L=2^k-1 candidate fiber, the bound q>=k-1 from transition count is not attainable. If depth k-1 were sufficient, its full binary tree would need exactly 2^(k-1)-1 internal nodes; initial T=2^k-2 and every internal node can remove at most two transitions. Thus the tree is perfect, all leaves monochromatic at its last depth, and every query drops exactly two transitions in the sum for its daughters.

At the root, a physical interval is a contiguous linear gap block. To remove two color transitions it must cut at two interior boundaries; the selected interval is an odd-length strictly alternating block with endpoints of the same color. Follow that selected branch. At each node where the surviving candidates are such a contiguous odd alternating block, its circular closure edge has zero transition. To remove two transitions, the next interval must select a strictly internal odd-length subblock (otherwise it cuts at most one actual differing-color boundary). Follow that selected subblock. At the final internal node of this branch, T=2 (leaves both T=0 and the query must remove exactly two). The surviving block is exactly three consecutive physical gaps, with colors A,B,A. The only possible interval that cuts both transitions must contain precisely the middle gap, excluding its immediate physical neighbors. That is an adjacent interval already read in the initial cycle, contrary to once-only reading. Therefore depth is at least k, matching the ordinary full-reconstruction upper bound after the natural cycle. This argument is specific to physical no-reread, and does not transfer to an arbitrary first-stage graph.

## Literal actual-prime base case (k=2)
Both lower bounds hold **unconditionally** for three-gap windows with all ordered residues mod12 given. Without span, use first transcript (1,2,1;10), where 10 is reported total half-gap span. Actual candidate tapes and prime lists:
- (1,2,1): 5,7,11,13 (zero; span report lied);
- (7,2,1): 293,307,311,313 (positive; first report lied);
- (1,8,1): 6761,6763,6779,6781 (zero; second report lied);
- (1,2,7): 857,859,863,877 (positive; third report lied).

All have ordered residues (5,7,11,1) mod12. Their candidate order alternates exactly. Two additional interval reads necessary and sufficient after the four initial natural-cycle reads.

For trusted exact span 16 and adjacent reports (7,8,7), the three literal tapes are:
- (1,8,7): 2801,2803,2819,2833 (positive);
- (7,2,7): 24749,24763,24767,24781 (zero);
- (7,8,1): 46649,46663,46679,46681 (positive).
Both list pairs of length-two available intervals have mixed target statuses, so one additional interval cannot finish; two suffice. Ordered residues again agree. All seven displayed windows verified by independent trial division. The seven-gap whole-fiber search through 20 million found no such common basis; not an impossibility claim. 
