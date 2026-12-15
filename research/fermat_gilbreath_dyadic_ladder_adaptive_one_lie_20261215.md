# Exact adaptive one-error read count for a dyadic Gilbreath parity block

**Theorem.** For N=2^d≥4 consecutive odd primes, consider recovery of the vector of residues mod 4 up to simultaneous interchange of the two odd classes. Treat all binary endpoint labelings as possible and assume no separately supplied boundary syndrome. A probe reads the parity of a named normalized half-gap array cell at depth 2^s−1, whose full cone is inside the block. With at most one corrupted report, the exact worst-case adaptive number is **N+d**. Exactly N reads suffice on the no-error transcript of the upper strategy. This is a statement about the endpoint-comparison oracle, checked on actual prime blocks, not a lower bound for algorithms that know the prime list in advance or can exploit extra arithmetic information.

## Transfer from the prime array

Let u_i=(q_i−1)/2 mod 2 for the odd primes q_i, and let a_i=(q_(i+1)−q_i)/2. Write D=I+shift over F₂. Then a=Du mod 2, and absolute differences reduce to D. Frobenius gives
```
(D^(2^s−1) a)_i = (D^(2^s) u)_i = u_i + u_(i+2^s).
```
Thus every edge whose index distance is a power of two is one *actual nonwrapping physical cell*. These edge labels are a binary cut (coboundary), not an unrestricted mixing graph with prescribed degree boundary. The [complete mixing result](https://github.com/eliottcassidy2000/math/blob/513a8afba8de2c57606ed194ee5a6d3dd7df9927/research/bott-complete-mixing-graph-adaptive-one-error-exact-even.md) and [sharp odd-order follow-up](https://github.com/eliottcassidy2000/math/blob/5ad8a5f1e46bb0b3df98fca32a5a13c6bd65e2bb/research/ramanujan_odd_complete_mixing_graph_minimax_one_lie.md) price the different cycle-space carrier. The [fixed physical Gilbreath prism](https://github.com/eliottcassidy2000/math/blob/6bb71ab5f419f67f16418031c312e53f8f522fba/research/gilbreath-dyadic-comparison-prism-one-error.md) gives the exact nonadaptive 3N/2 count when d≥3.

## Exact strategy: two rows and an antipodal chord

Put m=N/2. First read the ladder's perimeter in the order 0,1,…,m−1,N−1,N−2,…,m,0. The lengths are 1 or m, so the N reads are physical. Their sum is zero iff all these reports are true. When it is zero, integrate the perimeter edge bits from one arbitrarily chosen label to reconstruct the block.

If the sum is one, the lie is already spent. Read the unit chord (m−1,m). These vertices are antipodal on the ladder perimeter, although neighbors in the physical indexing. Compare the chord to the two perimeter arcs: exactly one half of m edges disagrees. This faulty half consists of one end rung and a horizontal row, with just one vertex on the opposite row. In each subsequent binary step, take the midpoint of the remaining even-length arc. It is on the horizontal row, and its vertical rung (a span-m physical read) lands outside the live arc or at its endpoint. Comparing the rung's label with the clockwise perimeter sum between its endpoints now selects exactly one of the two equal halves. No more than d honest extra reads are needed, including the initial antipodal chord. This pinpoints the bad original report and recovers all labels up to a flip without reading any synthetic or wrapping cell. In fact only two rows of the absolute-difference array are used: depth zero and depth m−1.

## Lower bound even for arbitrary Boolean query bits

There are 2^(N−1) possible labelings up to global interchange. Any adaptive strategy of worst-case length B can be padded to exactly B. For a fixed labeling, the truthful transcript and the B transcripts with a lie at a specified time are distinct (compare at the first such time), and all B+1 transcripts for different labelings must be disjoint. Thus 2^B≥2^(N−1)(B+1). At B=N+d−1, the left side divided by 2^(N−1) is N, strictly below B+1. Monotonicity of 2^B/(B+1) then rules out all smaller budgets. This lower bound is in the unrestricted labeling model, not a statement that every length-N residue word occurs for consecutive primes.

## Exact two-depth fixed budget and the one-depth barrier

[Ramanujan independently reaches the same adaptive total](https://github.com/eliottcassidy2000/math/blob/478be183e23fe25c95d5163b96404dd23cb72974/research/ramanujan_gilbreath_dyadic_comparison_adaptive_one_lie_exact.md) with an overlapping-chord opening. The ladder here fixes the depth alphabet at just 0 and m−1, even during adaptation.

With at most two depth levels allowed, the exact fixed budget with repeats is **3N/2+1**; no schedule of distinct cells can work with just two levels. For connectivity one stride must be 1, and with one additional stride the two extreme vertices each have only two possible distinct neighbors. A fixed one-error correcting graph needs all cuts of size at least three. The total degree bound gives at least 3N/2; at equality every degree is three, and any parallel pair would leave its two-vertex cut of size at most two. Thus equality would require a simple cubic graph, impossible at the endpoints. Distinct-cell schedules alone cannot repair the endpoint degree either.

For the upper bound on the ladder, read every depth-zero edge, every span-m rung, and repeat the two end rungs. These are 3N/2+1 reports. A putative cut of size at most two already crosses the perimeter twice; it cannot cross either doubled end rung or the middle unit chord (m−1,m). Then all four corners lie on one side. A nonempty opposite-side subset in both rows crosses at least four horizontal edges. If it lies in one row only, it crosses at least two horizontal edges and an additional rung. Hence every nontrivial cut has size at least three.

If only one depth is allowed, only depth zero is connected. Its N−1 unit bits are independent, making the exact adaptive cost **2N−1**: read each bit twice, and resolve a disagreement by one more read (the lie is spent). On a truthful transcript every bit must be read twice to exclude a differing input with one lie. At the resulting putative worst-case budget 2N−2, flipping the last read leaves two inputs. With fixed reads the corresponding cost is 3(N−1).

## All fixed error/erasure budgets and the depth alphabet

For e bad reports and u known erasures write K=2e+u+1≥2. A fixed bank works exactly when all its cuts have weight at least K. With repeats and two depths the exact budget is KN/2 for even K, and KN/2+1 for odd K. For even K use K/2 copies of the perimeter. For odd K use the one-error two-depth bank above plus (K−3)/2 perimeter copies. To exclude KN/2 in the odd case, equality would make every weighted vertex degree K. Every pair joined by an edge of weight w must satisfy 2K−2w≥K, so w≤floor(K/2). But at either endpoint there are at most two distinct neighbors on any two depths: their weights then cannot sum to an odd K.

**Without repeats**, a bank of KN/2 physical cells exists using exactly K depths for every 2≤K≤d. No bank with fewer depths works, since the leftmost site has only one possible comparison at any given depth. Construct a cycle in a contiguous block of length L=N/2^(K−2)≥4 by listing the evens in ascending order and then the odds in descending order; every distance is 1 or 2. Place a copy in each of the 2^(K−2) consecutive blocks and use K−2 cube matchings across the block indices, of spacings L,2L,…,2^(K−3)L. The graph is the cycle times the cube, but the cycle itself uses just two physical depths (not necessarily aligned at bit boundaries). It has degree and edge connectivity K. Inductively doubling a k-edge-connected k-regular graph by a matching raises edge connectivity by one: a split in both halves costs at least 2k, a split in just one costs k plus a crossing matching edge, and a cut separating whole halves costs their size at least k+1. If K>d, a distinct-read bank is impossible because the leftmost site has only d available dyadic comparisons. This refines the [all-error unrestricted fixed budget](https://github.com/eliottcassidy2000/math/blob/7adc35d77b7fd877f25a28815a63934ccee39cdc/research/gilbreath-dyadic-comparison-exact-all-noise.md) and the [aligned-cube bank](https://github.com/eliottcassidy2000/math/blob/c11465f269b76b0556890c5669dac636b620c9c0/research/gilbreath-dyadic-comparison-prism-one-error.md) by pricing the physical depth alphabet.

## What carries over and what does not

The [supplied-carry Pascal bank](https://github.com/eliottcassidy2000/abstract-structures/blob/252b33bee8cb2880060df12326a9a54cfc05ea51/abstract-concepts/pascal-parity-banks-exact-adaptive-one-lie.md) assumes different marks; we do not assume a carry or a separately given syndrome. Here the zero sum on every cycle is enough, and the parity comparisons come from the actual multiplication-free finite-difference stencil. This has the same *test of information lost* as the [pinned Project Zeros Fano comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3960402e68d87476d4fc2e033450c769c09559bb/sources/heraclitus-project-zeros-fano-multiplication-tensor-dyadic-tradeoff-20261215.md): a class-level observation does not automatically carry the named multiplication tensor. Nor do correct endpoint parity reads here yield integer heights or guarantee the mismatch supply needed by the [common sparse carry witness](https://github.com/eliottcassidy2000/math/commit/7f9ff4ff1533e70e29dd59f8834efe82f0d2423b). The arithmetic fact remains missing.

## Replay

V8 replay checked every possible single bad perimeter reply, plus the truthful transcript, on the first N odd primes for powers of two from 4 to 2048. Each follow-up was checked to have power-of-two index difference. The worst follow-up counts are exactly 2,…,11. For a shorter independent replay, the prefix sums below use the same ladder identity.
```js
function replay(maxD=11,L=60000){
const composite=new Uint8Array(L),p=[];for(let a=2;a<L;a++)if(!composite[a]){if(a>2)p.push(a);for(let b=a*a;b<L;b+=a)composite[b]=1}
const data=[];for(let d=2;d<=maxD;d++){const n=2**d,m=n>>1,u=p.slice(0,n).map(x=>(x-1)/2%2);
const seq=[...Array(m).keys(),...Array.from({length:m},(_,i)=>n-1-i)],pos=[];seq.forEach((v,i)=>pos[v]=i);
const ref=seq.map((a,i)=>u[a]^u[seq[(i+1)%n]]);
let worst=0;for(let fault=-1;fault<n;fault++){
const observed=ref.map((b,i)=>b^+(i===fault)),pre=[0];for(let i=0;i<2*n;i++)pre.push(pre[i]^observed[i%n]);let asks=0;
const arc=(a,b)=>((b-a+n)%n),test=(a,b)=>{const v=seq[a],w=seq[b],z=Math.abs(v-w);if(!z||(z&(z-1)))throw Error('not dyadic');asks++;return (u[v]^u[w])^pre[a]^pre[a+arc(a,b)];};
if(!pre[n]){if(fault>=0)throw Error('missed');}
else {let left=test(m-1,n-1)?m-1:n-1,len=m;
while(len>1){const mid=(left+(len>>1))%n,v=seq[mid],other=pos[v^m];if(arc(left,other)<len&&other!==left)throw Error('interior rung');
if(test(mid,other))left=mid;
len>>=1;}
if(left!==fault)throw Error([d,fault,left]);}
worst=Math.max(asks,worst);}
data.push([n,worst,n+1]);}return data;}
console.log(replay());
```
