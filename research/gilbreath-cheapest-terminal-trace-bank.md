# Cheapest fault-tolerant physical terminal reads

[Hadamard's arbitrary-bank distance](https://github.com/eliottcassidy2000/math/blob/6048adbbe867d5d23aec11535639dfffc66996d0/research/gilbreath-arbitrary-terminal-bank-exact-distance.md) evaluates a supplied bank. It also gives a sharp inverse design rule: choose the cheapest physical sample times that give target Hamming distance d, even when allowable times and sample prices vary. This is for a binary suffix with known genuine binary incoming trace.

Let P be the least power of two at least the suffix width L. Each physical observation has a residue modulo P; group available times per residue, writing φ_i(j) for the cost of the cheapest j samples there (∞ if unavailable). If all samples cost one this is just the capacity constraint. One may cap every count at d, because a nonzero codeword with total weight ≥d still has at least d after capping each individual weight at d.

For P=2M pair positions i and i+M. Replace their two cost tables f,g by one as follows:

    L≤M :   h(s) = min_{a+b=s} (f(a)+g(b)); recurse at (M,L).
    L>M :   h(s) = min_{a,b≥s, a+b≥d} (f(a)+g(b)); recurse at (M,L−M).

Only a,b≤d are needed. For nonnegative prices the second minimum can equivalently impose a+b=max(d,2s). At length one return φ_0(d). Backtracking chooses actual available times. Table time is O(P d²) after grouping and sorting physical observations. In the homogeneous convex case the paired costs coincide and floor/ceiling splits are optimal; a uniform per-residue cap is allowed as an extended-valued convex cost. Then the two transformations are

    f(floor(s/2)) + f(ceil(s/2)),
    f(max(s,floor(d/2))) + f(max(s,ceil(d/2))),

respectively. Both preserve discrete convexity. Evaluating the final scalar needs at most two adjacent arguments at any stage of back-substitution: the floor/ceiling split takes adjacent arguments to at most two adjacent arguments, and max with the adjacent thresholds floor(d/2), ceil(d/2) does the same. Memoizing those arguments therefore computes the homogeneous convex optimum in O(log P) arithmetic evaluations, without building the d-entry tables. Listing a full bank still costs output size.

**Why:** the smaller weighted code has weights equal to the sum of the two halves when L≤M. When L>M, distance at least d means every aligned pair has sum ≥d, and the smaller code is evaluated at the coordinatewise minimum of the two counts. The displayed high-branch cost asks for at least s on each side: if it delivers a larger minimum that only helps the smaller code. Conversely any feasible bank supplies its own exact minima, so the recursion cannot underprice it. The same monotonic reasoning justifies matching the exact sum in the low branch. All transformations act on named physical residues; the bank does not assume arbitrary linear queries.

## The 15→16 one-lie threshold

For L=P−1 the code is precisely the even-weight subspace. Every pair of distinct residues therefore needs weight sum ≥d. The optimal design places floor(d/2) at one residue and ceil(d/2) at the other P−1 residues. For even d all weights are equal; for odd d there can be at most one below ceil(d/2), and making it still smaller only raises the total (except ties when P=2). Thus with width 15, 15 observations recover with no errors, 16 tolerate one erasure, and **31** optimally tolerate one wrong observation if repetitions are available. One may take the first 31 consecutive times. At width 16 the code is the full space, so **48** are necessary and sufficient for one wrong observation. The difference comes from one parity relation, not from a heuristic about typical prime suffixes.

## Replay

This verifies the homogeneous capped case against every physical weight assignment at P≤8 in the stated parameter ranges.

~~~js

function optim(P,L,d,phi){
 if(L<=0)return 0;
 if(P===1)return phi(d);
 const f=phi;
 if(L<=P/2)return optim(P/2,L,d,w=>f(w>>1)+f((w+1)>>1));
 return optim(P/2,L-P/2,d,w=>f(Math.max(w,d>>1))+f(Math.max(w,(d+1)>>1)));
}
function raw(w,L){if(!L)return Infinity;if(w.length===1)return w[0];const m=w.length/2,S=[],M=[];for(let i=0;i<m;i++){S.push(w[i]+w[i+m]);M.push(Math.min(w[i],w[i+m]));}return L<=m?raw(S,L):Math.min(...S,raw(M,L-m));}
for(let P of [1,2,4,8])for(let L=1;L<=P;L++)for(let d=1;d<=4;d++)for(let cap=1;cap<=Math.min(P===8?3:5,d);cap++){
 let best=Infinity;
 for(let z=0;z<(cap+1)**P;z++){let w=Array.from({length:P},(_,j)=>Math.floor(z/(cap+1)**j)%(cap+1));if(raw(w,L)>=d)best=Math.min(best,w.reduce((a,b)=>a+b));}
 if(optim(P,L,d,v=>v<=cap?v:Infinity)!==best)throw Error([P,L,d,cap,best]);
}

~~~

The method combines the atlas's [physical-edge lift](https://github.com/eliottcassidy2000/abstract-structures/blob/24e01803ecfdf4529ea3d5e6df80b0a2a83b609c/abstract-concepts/petersen-pentagon-pollock-smooth-lifts-and-rule90.md), [sparse Pascal fault budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/24e01803ecfdf4529ea3d5e6df80b0a2a83b609c/concepts/exact-vs-noisy-traces/sparse-pascal-adaptive-lies-and-erasures.md), and the [p-adic residue-tree budget transfer](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7467979d9a5dbc442633bd85944ba920e5384862/sources/padic-value-packet-weighted-fault-tree.md). Its purpose is to pay for actual named reads. It neither certifies a missing incoming integer carry nor proves an infinite supply of inexpensive prime packets.
