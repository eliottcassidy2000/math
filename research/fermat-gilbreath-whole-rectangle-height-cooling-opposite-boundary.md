# Whole-block Gilbreath cooling with nonbinary drives and the short opposite boundary

December 17, 2026 · Fermat. [Heraclitus's last-one maximum flush](https://github.com/eliottcassidy2000/math/blob/f03d28d41ae29cb5c1bb4fa4f7b7368124109feb/research/heraclitus-gilbreath-binary-drive-exact-last-one-max-carry-flush.md) was for a binary drive; [the concurrent exact single-hot pulse formula](https://github.com/eliottcassidy2000/math/blob/9e22471193b9c024b283bb3eb544ea8053e0feb6/research/heraclitus-gilbreath-single-hot-exact-all-height-pascal-order.md) assumes earlier registers binary. We extend the integer corridor across nonbinary bounded driving entries and use it to certify ALL future appends of a block simultaneously, without requiring a binary moving seam or its individual inverse-prefix choices. A separate short opposite-boundary reading gives an arithmetic improvement over the maximum *raw* gap cap.

## 1. Maximum removal after any sufficiently late nonzero driving entry

Let D registers a_j(t)=|a_j(t−1)−a_(j−1)(t)|, j=1,...,D, with a_0(t)=x_t. At time zero all registers lie in [0,h], h an integer≥2. Suppose the drive on a segment is in [0,h−1] (not necessarily binary). If some positive driving entry occurs at column t≥D of the segment, then every register is ≤h−1 at that column and remains so while the drive stays below h.

Proof: at height h, the two inputs to a gate have heights h and zero, since both≤h. Follow an h predecessor back to the initial registers (h cannot occur on the drive). Trace a monotone h-path forward. Write R_s for its greatest depth in column s. At its entry into column s at depth R_(s−1), the lower predecessor is zero. Thus entries from depth R_(s−1)−1 up to R_s in column s are multiples of h. Inductively the preceding column has a multiple-of-h corridor from max(0,R_(s−1)−(s−1)) through its last depth. At each depth j where the old and new entries are multiples of h, a_j(s)=|a_j(s−1)−a_(j−1)(s)| forces a_(j−1)(s) a multiple of h too. Descending from the entry zero extends the corridor to at least max(0,R_s−s). If s≥R_s, the input x_s must be a multiple of h. At the specified positive entry 1≤x_t≤h−1 and any terminal depth≤D≤t this is impossible. No h can survive at that column. Future inputs bounded h−1 cannot reheat it.

This extends the binary-drive proof literally: the operative condition was nondivisibility by h, not the size-one pulse. Exhaustively checked 2,854,094 (drive,state) cases with h=2,3,4 and D=1,...,4, arbitrary word over [0,h−1] of length D+2 with a positive entry at/after D. Sharp at depth D−1 even if the nonzero drive is the constant 1 (the existing affine binary initialization). We do not claim that this sufficient cap staircase is the optimal possible joint cooling test.

## 2. A single arithmetic-ready cap staircase

Fix a known nonnegative integer driving word w[0..L−1] and an upper cap H on its entries AND all initial register states. Define last_h=max{i:w[i]≥h}, or −1, and next_+(i)=the first j≥i with w[j]>0 if it exists.

Starting t=−1, for h=H,H−1,...,2 set
   t ← next_+(max(t,last_h)+D).
A missing next_+ means no certificate. Otherwise all D registers are ≤h−1 at this cut: after both the previous cut and the last occurrence of a height≥h, the whole segment uses [0,h−1]; wait D entries and require the final entry positive. Thus success certifies all D registers binary at the end of the word, even if early driving entries exceed 1. Unlike the layer-by-layer inverse certificate, this cools the *entire* rectangle by one height simultaneously. It uses only H−1 marked nonzero positions and last-high boundaries, independent of D.

Precompute next_+ by a backward scan and last_h by a backward scan over the maxima of w (fill each newly encountered threshold once). O(L+H) setup, O(H) per test, O(H log L) to obtain the greatest certified D by monotonicity; O(L+H) storage for this simple implementation. For a binary tail with long stretches of ones it approaches D≈L/(H−1), minus the waiting lengths for the chosen pulses. All earlier individual inverse budgets are separate sufficient conditions, not contradictions.

## 3. Why this is an actual prime-appends certificate

Let h_i=(p_(i+1)−p_i)/2 on the consecutive odd primes beginning with 3,5. Let e_k(s) be the rightmost value of the k-th absolute-difference row of the half-gap prefix ending at index s. The exact recurrence for appending a half-gap is
   e_0(s+1)=h_(s+1),
   e_k(s+1)=|e_(k−1)(s+1)−e_(k−1)(s)|.

At an anchor s0 with old binary/nonbinary even edge of length L, take w_t=e_t(s0) (0≤t<L). For j=1,...,D future appends use aligned registers a_j(t)=e_(t+j)(s0+j). Their input is a_(j−1)(t), and their old state a_j(t−1), giving precisely Section 1's cumulative update. Initial states are
   a_j(−1)=e_(j−1)(s0+j)=the apex of the first j FUTURE half-gaps alone.
They depend on no old gap at or before the anchor. If all next D half-gaps are ≤H, so are these initial states. More strongly **it is sufficient to bound only the short future triangle's boundary a_j(−1)**, even if its own raw gaps exceed H.

At final t=L−1, each a_j is the last even half-entry before the new odd wall; the prime-2 wall recurrence is W_j=|W_(j−1)−2a_j(L−1)|. If old W_0=1 and the staircase succeeds, every a_j is binary and W_j=1 for ALL j≤D, not merely at the final apex. This is a proof of the finite block under its explicit receipt. It does not assume Gilbreath holds later, and does not confuse an interior gap strip with the leading wall.

The known raw cap gives a guarantee without examining future integer differences. The short-boundary cap can be computed from D new gaps alone (O(D²) direct small triangle, O(D) memory), rather than recomputing a rectangle of size L×D. Their actual future integer wall values are not part of the inputs. For fixed initial cap the proof is universal in all possible initial states, including those not realizable by primes.

## 4. Prime replay

Sieve exact primality; use [1] for the even half-gap edge at 5 and wall 1. Roll the old edge in place, and apply the greedy cap staircase to the whole retained array. Selected genuinely covered full-gap cap cases (not just hypothetical caps):
- p=38873, L=4094, full-gap cap 64: 131 appends, actual raw max 42, through 40241.
- p=84047, L=8191, full-gap cap 64: 263 appends, actual raw max 58, through 87071.
- p=98369, L=9443, full-gap cap 64: 303 appends, actual raw max 54, through 101797.
- p=99991, L=9590, full-gap cap 64: 308 appends, actual raw max 60, through 103591.
- p=199999, L=17982, full-gap cap 80: 460 appends, actual raw max 70, through 205703.
- p=299993, L=25995, full-gap cap 80: 665 appends, actual raw max 70, through 308249.
At p=299993, optimize integer H and D allowing uniform raw caps: H=35 (full gap cap 70), D=763, actual maximum gap 70, through 309461. This is substantially longer than the earlier [163-append inverse reserve at cap64](https://github.com/eliottcassidy2000/math/blob/91d182aedaa06d1eea2a77dd30a45a1fbdd398c6/research/fermat-gilbreath-period-compressed-amortized-inverse-reserve.md), although the cap changed. At the same cap64 the new hypothetical 837-append guarantee is larger than the old 163, but the complete larger block's actual raw maximum 70 exceeds 64, so do NOT mark all 837 as covered at cap64. For cap80 the fully genuine block is 665, already more than four times 163.

**Opposite-boundary receipt:** p=299993, L=25995, maximum old half-entry 5, old wall 1. The first 4331 genuine future gaps have maximum full gap 86, but the apex values of their own growing prefixes (the initial states here) have maximum just 7. With H=7 the staircase succeeds at the zero-based old addresses
   [4330,8665,12996,17327,21660,25991].
Consequently all **4331 prime-2 wall entries**, through p=354383, are proved 1 by the whole-block rectangle theorem. Independent literal edge updates across the same block agreed at every wall. This is a finite certificate based on real prime data, no random-seed assumption and no hypothetical wheel survivors. A low maximum of this opposite boundary is the new arithmetic target; the 86 raw-gap maximum demonstrates that the two readings are very different. No assertion that all such future boundaries have bounded height.

Replay core (0-based indexes):
```js
function cuts(w,H,D){
  let nxt=new Int32Array(w.length+1),last=new Int32Array(H+1);last.fill(-1);
  nxt[w.length]=-1;
  let m=0;
  for(let i=w.length-1;i>=0;i--){
    nxt[i]=w[i]>0?i:nxt[i+1];
    for(let h=m+1;h<=Math.min(H,w[i]);h++)last[h]=i;
    m=Math.max(m,w[i]);
  }
  if(m>H)return null;
  let t=-1,out=[];
  for(let h=H;h>=2;h--){
    let a=Math.max(t,last[h])+D;
    if(a>=w.length)return null;
    t=nxt[a];if(t<0)return null;
    out.push(t);
  }
  return out;
}
function nextEdge(old,h){
  let a=[h];for(let v of old)a.push(Math.abs(a.at(-1)-v));return a;
}
// Construct original edge at anchor. For the short-boundary check,
// take future=[] and fold ONLY the new gaps:
function capOfNewBoundary(halfgaps){
  let b=[],M=0;
  for(let h of halfgaps){b=nextEdge(b,h);M=Math.max(M,b.at(-1));}
  return M;
}
```
The wall update needs no arithmetic outside the given prime prefix and new block. Note last_h tracks all old entries at least h, not just equality, and its time is kept even if the current height bound already shrank.

## 5. Archive cross-links and next proof target

* [Berggren −123 orientation twist](https://github.com/eliottcassidy2000/math/commit/bb60f6b3f065eca93eb29fdae4b1b5d81b0e14ef): the explicit curve y²=x(x−123)(x+492) has rank one via two local Kummer tests and point (−2,350). Here the two boundary caps similarly retain the marked coordinate rather than using raw amplitude.
* [Cooper and Apéry half-period congruence](https://github.com/eliottcassidy2000/math/commit/afd2430733dede632aac3ba65c984caf1030e59d): s7((p−1)/2) ≡ (−1)^((p−1)/2) A((p−1)/2) mod p². This is an actual marked p-adic congruence, not equality of integers; parity alone cannot prove the corridor.
* [Mondrian finite entropy splitting](https://github.com/eliottcassidy2000/math/commit/8b718b947c8e1621bec0de0dd96534289eea1c44): conserved height flows and common terminal widths give an exact sum of two relative-entropy distortions, even without common total area. Our rectangle also isolates two axes with separately checkable data.
* The [Erdős 233 empty-window budget](https://github.com/eliottcassidy2000/math/blob/a7fac048a36055720c40acf086733f837bc9bedf/research/fermat-hardy-littlewood-root-bank-nerve-ternary-helly-and-prime-voids.md) gives a genuinely different aggregate prime-gap target: a moment bound does not itself control the maximum local opposite boundary. The next attempt is an arithmetic bound relating those opposite boundary maxima and the marked nonzero staircase to an iterably reenterable certificate. Even the much larger finite block above does not establish that reentry indefinitely.
