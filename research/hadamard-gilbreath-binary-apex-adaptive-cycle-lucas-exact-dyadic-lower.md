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
