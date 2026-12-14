# One early-prime panel prices every future Gilbreath parity tail

Fix the first L odd-prime labels (or any L oldest binary symbols), and any order cutoff T≥1. Hide all later labels, and minimize the number of paid Pascal coefficients c_k=1 at orders T≤k≤N. This exact optimum, not just a lower bound, is ultimately periodic in endpoint index N with period 2M, for every dyadic M≥L with M>T. More explicitly, for N≥M it equals the optimum at a representative index between M and 3M−1. This upgrades the [earlier aligned-block permanent projection](https://github.com/eliottcassidy2000/math/blob/9ffd6f1ae36a6357abe085d09efc6f59fca401cf/research/heraclitus_gilbreath_permanent_binary_budget_by_projection_coverage_20261214.md) and [comparable-block observation](https://github.com/eliottcassidy2000/math/blob/a42f62d6d218b4e8bcbeba28f9c3ad6a2b7e9a50/05-knowledge/results/ramanujan_gilbreath_permanent_pascal_weight_from_early_prime_block_20261212.md) by retaining the exact coupled profile. It only concerns label-only completions. Using the theorem in induction still requires true shallow heights and a binary suffix.

## Proof: two adjacent high addresses are the only types

Write N=MH+r, 0≤r<M. The known oldest labels occupy reversed addresses N−L+1,...,N. They lie in at most two aligned blocks, with high addresses H and H−1, and their sets of low addresses depend only on r and L. A coefficient k=Mh+s contributes the low submask indicator [s⊆u] on a block of high address J exactly when h⊆J. This follows by splitting Lucas's submask condition into its high and low coordinates.

For fixed s, a coefficient with h=0 gives a common contribution to both blocks, and costs 0 for s<T and 1 otherwise. An h>0 that contributes to both blocks is redundant because the h=0 copy has at most the same cost; duplicate contributions cancel over F2 and never help a minimum. A high coefficient that contributes only to block H always exists: take h equal to the lowest set bit of H. A high coefficient contributing only to block H−1 exists exactly when H is even, since H−1 is a submask of H for H odd, and for H even the bottom bit of H−1 is absent from H. All high coefficients have unit cost since k≥M>T. No other useful profiles exist. If a representative Mh+s would exceed N, it cannot give a nonzero profile on the visible positions: submask inclusion on any visible j≤N would force k≤j. This also handles partial last blocks or when the known tape is wholly inside one block.

Thus the available distinct priced profiles depend just on r and the parity of H. Swap H for 1 if it is odd, or 2 if even; the visible pattern and every attainable sum-cost remain unchanged. The [exact hidden-label recursion](https://github.com/eliottcassidy2000/math/blob/41303ba9edf0cdede3f2c84c0d3fb2f1eac7e2db/research/heraclitus_gilbreath_hidden_label_exact_tail_and_tiling_majority_20261214.md) now runs on at most 3M symbols irrespective of the real depth. The identity was cross-checked on 3,000 small random label patterns and later endpoints against the full-length recurrence.

## Permanent prime floors

The numbers below minimize over *all* 2M phase representatives, not just sampled future ranks. Every later label is arbitrary. L counts odd primes starting at 3, and T counts Pascal orders (the old half-edge driver at depth j has order j+1).

| Known labels L | First order T | Last known prime | Guaranteed paid drivers for every N≥M |
|---:|---:|---:|---:|
| 256 | 25 | 1621 | 70 |
| 512 | 161 | 3673 | 108 |
| 768 | 161 | 5851 | 191 |
| 1024 | 161 | 8167 | 278 |
| 1536 | 161 | 12911 | 449 |
| 2048 | 161 | 17881 | 622 |
| 2048 | 512 | 17881 | 507 |
| 364 | 161 | 2467 | 60 |
| 365 | 161 | 2473 | 63 |

The last two minima use M=512. Thus 365 is the least number of oldest labels that uniformly forces at least 62 paid drivers for every N≥512 at order cutoff 161 in the label-only observer; the 364-label counterphase is H=1,r=4, with an attaining binary completion. These are small fixed-data certificates for an infinite endpoint range. They do not give growing cutoffs or heights for free.

## Attach the floor to a real thermal event

The [sparse hot ledger](https://github.com/eliottcassidy2000/math/blob/76d030fe6527951eab7d4c137a980e9ac40e7ab5/research/heraclitus_gilbreath_sparse_hot_event_cooling_and_pascal_jumps_20261214.md) gives exact arrival h at C, the first old binary depth. A half-height h needs at least h−1 ones in old depths ≥C. Set T=C+1 and ask the finite anchor oracle only how many paid orders survive. For these actual launches, the fewest oldest labels that suffice with the true arrival and binary-tail start held fixed are:

| Next prime | Old cutoff C | Arrival h | Need | Fewest known oldest labels | Last known prime | Floor (one fewer) |
|---:|---:|---:|---:|---:|---:|---:|
| 3826157 | 5 | 52 | 51 | 123 | 683 | 52 (50) |
| 10343903 | 8 | 56 | 55 | 170 | 1019 | 60 (54) |
| 15204131 | 5 | 60 | 59 | 165 | 983 | 65 (56) |
| 17051887 | 9 | 63 | 62 | 147 | 857 | 66 (59) |
| 17051981 | 160 | 2 | 1 | 167 | 997 | 3 (0) |

For the 17,051,707 → 17,051,887 launch (the largest residual demand in the direct 256-strip scan through 20 million), the actual shallow arrival is 63. The first 147 labels, ending at 857, already force **66** paid drivers after it; the last million or so label bits were not used in that count. With 146 known the exact parity floor is 59, which would not certify the 62-unit bill. The sharp number is for this parity observer; it is not a minimum under primality or extra restrictions on the possible parity layouts.

### Replay inputs

Use the exact weighted recurrence in the linked hidden-label note, with w0=0 and w1=1 on [T,N]. Sieve the oldest odd primes. Phase computation does not need a sieve anywhere near the true N.
```js
function floorAt(N,L,T,oldest,price) {
  const M=2**Math.ceil(Math.log2(Math.max(L,T+1)));
  if(N>=M)N=((Math.floor(N/M)%2)?1:2)*M+(N%M);
  const d=2**Math.ceil(Math.log2(N+1)), known=new Uint8Array(d);
  for(let j=0;j<L;j++)known[N-j]=(oldest[j]>>1)&1;
  const w0=new Int32Array(d),w1=w0.slice();w1.fill(1,T,N+1);
  return price(known,N+1-L,w0,w1);
}
function uniform(L,T,M,oldest,price){
  let best=Infinity;
  for(const h of [1,2])for(let r=0;r<M;r++)
    best=Math.min(best,floorAt(h*M+r,L,T,oldest,price));
  return best;
}
// Indices N for the five launches above:
// 271741, 685901, 983013, 1094419, 1094423.
```
In calling uniform, take the least dyadic M≥L with M>T, or any larger selected M if its endpoint domain is intended. For example the 365-label check uses M=512. The input cutoff and arrival can be reconstructed directly by updating the first 256 even half-edge cells from the genuine consecutive-prime gaps; determine the last old hot site, then read the new arrival one depth past it. This computes no odd wall.

The new rigorous target is an inequality relating true arrival excess and cutoff to the finite-anchor table as these parameters grow. The table itself does not prove such an inequality, and the fact that the true parity budget is often far larger is not a substitute.

## One anchor for both observed thermal maxima

At T=162 the same phase scan gives 60 for the first 364 labels, **62** for the first 365 (least phase H=1,r=18), and 108 for 512. Thus the labels through prime **2473** guarantee the **62 half-height decrements** beyond any old cutoff C≤161, for every N≥512, while allowing every subsequent label to vary. This covers both finite maxima found through 20 million: C≤161 and arrival excess ≤62. It remains conditional on those inequalities for any new launch; arbitrarily deep hot seams already rule out treating the fixed cutoff as permanent. The finite cutoff is not being claimed as a new verification range.
