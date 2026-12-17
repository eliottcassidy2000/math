# Match the density before the Pascal inverse, not after it

The [two-cost distribution](https://github.com/eliottcassidy2000/abstract-structures/blob/13fc86c0224e4f6c921d27fbd26a3bba76d304ca/abstract-concepts/gilbreath-pascal-reserve-pair-law-all-horizons.md) and the [fixed-weight fold law](https://github.com/eliottcassidy2000/math/blob/57ca6415d93e625a5f1448b8444af5cb3d0975b7/research/gilbreath-pascal-reserve-fixed-original-weight-law.md) condition on the Hamming target fed to the decoder, possibly **before its XOR folds**. To match the density of a genuine binary half-gap tail, a different conditioning event is needed: count its ones **before forming the particular inverse**. The two fair unconditioned laws agree (the inverse is invertible); their fixed-weight laws can differ even in parity.

Let b be an original marked binary word of length N, Δ=I+S the zero-padded backward XOR difference, D=Δ⁻¹, and C_k the first k Pascal columns. Here k<N. In the cap-one model the score is dist(D^k b,C_k). In the moving-seam inverse relaxation it is the same number: assign free values to the first k entries of Δ^k z, and use b on positions k,…,N−1. Taking those free values from b yields the coset D^k b+C_k. Changing the first k original entries thus never changes the score.

## Two exact statistics at all horizons

At fixed original weight W there are exactly binom(k,W) words having zero reserve. The zero word is a valid inverse exactly when all the original entries at positions ≥k are zero. More generally the fixed-weight measure is a weighted census of length-(N−k) suffixes, with multiplicity binom(k,W−weight(suffix)); not a constraint on the transformed target's weight.

For N=2^m, every Pascal column of index <k<N has even weight, so reserve parity equals the parity of D^k b. By the inclusive prefix XOR formula it is (D^(k+1)b)_(N−1). The coefficient of b_i is binom(N−1−i+k,k) mod 2, which by the no-carry form of Lucas is 1 exactly when i contains all set bits of k. Thus the score is odd exactly when the original bits on this named set have odd weight. Its size is s=2^(m−popcount(k)), and the number of odd scores at total original weight W is

    Σ_(j odd) binom(s,j) binom(N−s,W−j).

E.g. N=16,k=5,W=8 gives 6,336 odd scores. The fixed-weight-eight **target** census at those parameters has no odd scores.

## Closed generating law at dyadic horizons

When k is a power of two, D^k is prefix XOR separately on each lane of indices mod k, and C_k adds one independent phase per lane. For a lane of length l, the first source bit toggles the whole lane and does not change the minority score. Start the transformed lane phase at zero and let j be the number of jumps; it is exactly the number of ones in the other l−1 original source bits. If the phase word contains w ones, the number of possible phase words is

    F(l,j,w) = comp(l−w, floor(j/2)+1) · comp(w, ceil(j/2)),

where comp(x,r) counts positive ordered compositions into r parts, with comp(0,0)=1 and comp(x,0)=0 otherwise. This is just the count of successive zero-runs and one-runs. The lane contributes the polynomial

    (1+u) Σ_(j,w) F(l,j,w) u^j z^min(w,l−w).

Multiply over lanes, extract [u^W], and divide by binom(N,W) for the uniform fixed-original-weight distribution. In the especially transparent case N=2k, each lane has length two: its minority weight is exactly the second original bit. So the score is the number of ones in the second half, with hypergeometric counts binom(k,h)binom(k,W−h).

## Exact checks and two genuine snapshots

Exhaust all 12,870 original words of width 16 and weight eight. Counts below are listed from score 0 upward, with internal zeros retained:

    k=4:  [0,0,24,816,3190,4496,3096,1088,160]
    k=5:  [0,32,612,2520,4448,3520,1468,264,6]
    k=8:  [1,64,784,3136,4900,3136,784,64,1]
    k=11: [165,3168,4917,3696,924]

Replay by applying inclusive prefix XOR at each stride 2^j whose bit in k is set, then computing the distance with the linked half-size decoder. This reproduces the zero and parity checks and, for k=4 and 8, the lane polynomial. The published fixed-before-fold **target** histogram at k=11 has counts 902,10432,1536 at distances 0,2,4; it is answering a different question.

A descriptive prime-side comparison: roll the exact half-gap right edge from prime 5; at the indicated prime take its longest terminal binary suffix. Segment from its marked start into disjoint 16-cell blocks, ignore any incomplete final block, and keep only blocks with eight original ones. Compute the local score assuming free boundary bits at the block edge:

    prime    retained blocks    mean score k=4    mean score k=8
    38873          50                 5.1200              3.9800
    84047          96                 4.8750              4.0625
    exact matched-density null        5.0667              4.0000

The two tapes do not show a consistent upward displacement in these means. This is a local finite comparison, not a statistical independence assertion, a hypothesis test across overlapping prime histories, or a lower bound on the moving reserve needed to prove Gilbreath.

The [marked matrix halves](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) keep the sites distinct through a fold; the [periodic syndrome reserve](https://github.com/eliottcassidy2000/math/blob/4b7650bfa11d67a6aa64065a4c0fe6b6a62e0c3b/research/weil-gilbreath-periodic-syndrome-tail-reserve.md) identifies the free phases without identifying different probability laws; and the [Pascal marked pulse atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-quadratic-pulse-rank.md) gives a parallel warning that counts without address ownership do not determine the response.
