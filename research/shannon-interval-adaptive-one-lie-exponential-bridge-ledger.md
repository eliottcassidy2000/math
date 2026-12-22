# Exact adaptive one-lie interval reconstruction: the exponential check ledger

This complements the fixed-bank min-cut theorem of the prime-cut atlas. It is an exact unrestricted-tape reconstruction result, and an adaptive **upper bound** for actual-prime apex computation. It does not assert an actual-prime or apex-only adaptive lower bound.

## Model and theorem

There are n quotient height sites after all trusted physical interval differences are contracted, with one marked ground and the offsets inside each trusted component supplied exactly. The paid read is a physical interval difference, and one arbitrary unannounced error is allowed; no physical interval can be read twice. All pairs of physical sites are eligible. The tape is integral positive half-gaps; arbitrary specified coordinate residues can be included as trusted information. Exact span is optional (if known it is the special contraction of two endpoints).

For n≥4, the exact worst-case adaptive number of reads to reconstruct every height is

[
T(n)=n-1+R(n),\qquad R(n)=\min\{r\ge0: 2^r\ge n+r\}.
]

For n=3 this formula also holds if a trusted component contains at least two physical sites (first check cycle may have length three with endpoint parallel reads). With three uncontracted vertices there is no solution because all three edges form only a triangle. For n=2, three distinct parallel physical reads are necessary and sufficient, matching the formula if available. For n=1, zero suffice.

For example with trusted span on eleven gaps, n=11, the unrestricted adaptive optimum is 14, versus fixed 17. At n=5 it is 7 versus 8. For actual-prime windows these same upper bounds apply to both exact apex and zero-versus-positive. The lower bound below is for reconstruction on unrestricted positive integral tapes, and must not be confused with the fixed apex lower bound from actual-prime witnesses.

## Upper bound: decreasing cycle capacities

Write b_i=number of new quotient vertices introduced at check i. Choose positive b_i≤2^(R−i)−1 with sum n−1, taking the largest possible first and then greedily until done; possible since the available sum from i=1..R is 2^R−1−R≥n−1. Query a cycle of b_i+1 edges on the new vertices and the trusted marked ground (or already certified vertices). All readings of a cycle with zero signed sum must be correct: exactly one wrong nonzero answer would create a nonzero sum. Thus the honest checks validate all their tree edges, and the total clean count is n−1 plus the number of checks actually used.

If a cycle has nonzero sum, the one lie has been spent somewhere in that cycle. For each of its c=b_i+1 possible wrong edge positions, there is a distinct corrected potential vector: relative to the values from the open path the correction is a step of known size at that edge. A query against the ground at any interior position separates candidate edges into a prefix and suffix. A balanced split gives the edge position in ceil(log2 c) fresh physical reads. With a trusted ground consisting of several physical sites, its two or more copies provide the unused endpoint reads needed for the split. In later cycles, another previously validated vertex serves the same purpose, with no repeated physical edge. A two-edge cycle can use parallel ground reads or two contacts to distinct validated vertices; once defective, a third validated contact resolves its two candidates.

For the first cycle when there are no duplicate ground contacts, c≥4 (n≥4 and greedy choice). Use chords of the cycle: a chord's signed residual separates the wrong-edge candidates into its two arcs. Initially choose a balanced chord; later the candidates lie in a proper contiguous arc of at most ceil(c/2) edges. Split at its midpoint vertex, choosing a nonneighbor outside the candidate arc as the chord's other endpoint. Such a vertex exists because c≥4; when the candidate arc has two edges, its midpoint's opposite nonneighbor lies outside it. More explicitly, the complementary arc contains at least two edge endpoints and one outside interior vertex, and the two immediate neighbors of the midpoint are inside the candidate arc except when splitting near an end, in which case at least one of the complementary vertices is still nonadjacent. A splitting chord cannot have been previously queried, since then all surviving candidates would give the same answer. Thus each remaining binary split is achievable once-only.

After locating the mistake, all remaining reads are fault-free, so finish with a tree attaching each remaining vertex. In total the paid count is n−1+i+ceil(log2 c)≤n−1+R regardless of where the lie falls, including the honest path.

## Lower bound: bridge mass and causal binary decisions

Suppose a deterministic algorithm always uses at most T=n−1+R reads. Give it a baseline honest tape with each half-gap much larger than a common positive residue modulus q. Its honest query graph must end connected: otherwise changing the component offset by q preserves all reads while changing a height. It also cannot end with a bridge, since shifting one side by q preserves every other answer, and the bridge can be the one lied-about read. These nearby alternatives respect positivity, any prescribed residues, and trusted offsets.

Number the redundant reads, namely those whose endpoints were already connected before the read, by i=1,...,R_0≤R. Every other read joins two components and creates a bridge. Before redundant read i, contract the bridgeless blocks of its connected component; the resulting bridge graph is a tree. Let b_i be the number of bridge edges on the tree path between that read's endpoints. Exactly b_i bridges cease to be bridges when the read is added. Every one of the n−1 joining edges must cease to be a bridge at some point of the honest transcript, so sum_i b_i=n−1.

Instead of the honest answer at redundant read i, return the baseline difference plus q. There are b_i+1 viable histories consistent with all answers so far and exactly one error:
- the new read itself is false and the original baseline is true;
- for each bridge along that tree path, shift a shore of its bridge cut by q in the orientation making the new read true, and declare that earlier bridge read the unique lie.

The candidates differ in actual heights, because their shifts begin at distinct edges along the marked path. On the component containing the exceptional cycle these shifts are nested step functions, with possible common translation. On every other component coefficients are still free. From then on, a joining read can always be given a common answer for all surviving candidates by translating the component being attached; if attached to the marked component its vertices inherit the step function of the attachment vertex. If it contains the ground, shift the marked component instead, which changes only the common translation. Thus each subsequent redundant query has at most two distinct forced answers across the candidate set: the difference of two nested indicator steps takes only zero and one signed nonzero value. All actual potentials can stay within q of the baseline after normalizing, so positivity and residue restrictions remain satisfied. Joining reads have spent no candidate information, and connectedness is still required for reconstruction.

By answering each redundant query with a largest compatible subset, at least ceil(log2(b_i+1)) further redundant reads are needed. The total number of joining reads on this branch is still n−1, since the final graph must be connected and each join merges two components. Consequently b_i+1≤2^(R−i) for every i on the honest path. Summing gives

[
n-1=\sum_i b_i\le\sum_{i=1}^{R}(2^{R-i}-1)=2^R-1-R.
]

This proves the matching lower bound. The role of information is not a generic entropy inequality: it is the order of the hidden cut along the actual bridge path, which forces each subsequent informative query to be binary even though the physical answer is an unbounded integer.

## Related results and scope

The [full-height fixed-count min-cut theorem and actual-prime atlas](https://github.com/eliottcassidy2000/math/blob/0d7ba20ea981b975858e91950c53667512eb0afc/research/shannon-gilbreath-all-physical-cuts-nine-ten-and-eleven-atlas.md) prices a predetermined read bank. The adaptive cycle policy instead pays for the actual point of failure, and its fixed clean path need not withstand an unobserved second corruption. Heraclitus/Hadamard's exact fixed fault spectra use different quantifiers. In the actual-prime setting there can be extra constraints on which alternative potential histories are realizable, so the unrestricted lower bound does not prove an actual-prime adaptive optimum. The binary apex target may also distinguish fewer candidates than full reconstruction. These are open extensions.

```js
for(let n=3;n<=32;n++){
 let R=0;while(2**R<n+R)R++;
 let left=n-1,B=[];for(let i=1;left;i++){let b=Math.min(left,2**(R-i)-1);if(b<=0)throw Error("capacity");B.push(b+1);left-=b}
 if(B.some((c,i)=>i+1+Math.ceil(Math.log2(c))>R))throw Error("budget");
 console.log(n,n-1+R,B);
}
```
