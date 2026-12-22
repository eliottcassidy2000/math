# Sharp odd and nondyadic seed envelopes for automatic Collatz tails

**Proved** for positive seeds whose shortcut orbit reaches {1,2}, normalized MSB-first binary DFAO with at most m states. This extends [Heraclitus's power-of-two law](https://github.com/eliottcassidy2000/math/blob/a6438b67eaa9ed327cf78ca665c99d82718db8c1/research/heraclitus-collatz-powers-two-exact-normalized-dfao-state-law.md) and [Hadamard's last-deviation theorem](https://github.com/eliottcassidy2000/math/blob/5a3351d9bf37a021046cb1620c12c72e66c93000/research/hadamard-collatz-automatic-periodic-sources-six-state-pairgraph-sharp-height.md).

Put N=2^(m-2), m>=3. The three sharp maxima are:
- overall: 2^(N+1);
- odd: (2^N-1)/3;
- not a power of two: (2^(N+1)-2)/3 for m>=4.
At m=3 there is no nonpower in this class. At m=4,5,6,7 the odd maxima are 5,85,21845,1431655765, and nonpower maxima 10,170,43690,2863311530. The latter is exactly twice the former.

## Upper bounds

For completeness, if the tape is not globally alternating, its normalized start state cannot be reached at a positive address u. Otherwise appending arbitrary leading zeros followed by any fixed suffix gives arbitrarily late copies of the same output with the correct final parity, hence the tape was globally alternating. At least two states are persistent, since both outputs occur infinitely often. For the last exceptional address n>0 with L binary digits, every proper nonempty prefix must be transient: replacing a persistent prefix by arbitrarily large addresses in the same state would preserve the suffix's final parity but force the eventual output. These prefixes must be distinct, since repeating a state along the word permits pumping. Thus L-1 <= m-3, n<N. The n=0 case also satisfies this. Globally alternating tapes correspond only to 1 and 2 by the bijection between parity prefixes and residues modulo powers of two.

Let T be first entry into {1,2}. If T>0, entry is necessarily 4 -> 2, since the only positive shortcut predecessor of 1 is 2 and those of 2 are 1,4. Hence the last exceptional address is T-1 (zero where the eventual phase would be one) and T<=N.

Let k count odd shortcut steps before T. Every even reverse step doubles; every odd reverse step is (2y-1)/3 <2y/3. Thus if k>0, x<2^(T+1)/3^k. If k=0 the seed is a power of two, with x<=2^(N+1). If k=1 with its odd step at position j, the exact marked formula is

    x=(2^(T+1)-2^j)/3,
    j=T+1 mod 2.

For a nonpower seed, T<N or k>=2 gives x<2^N/3 or x<2^(N+1)/9 respectively, both below the claimed maximum for N>=4. In the remaining case T=N,k=1, j must be odd; j=1 is optimal. For odd x>1, if k=1 then j=0, forcing T odd <=N-1 and the claimed odd maximum. If k>=2 the upper bound 2^(N+1)/9 is below the odd maximum for N>=2. For m=3, T<=2 and direct reversal from 2 shows only powers of two.

## Exact m-state constructions

Use initial state I (leading zero loop), transient states t_l for canonical positive prefix lengths l=1,...,m-3, and persistent pair A_0,A_1. Both persistent states transition on b to A_b. A positive first digit goes to t_1; successive transient steps increment length irrespective of digit. At length m-2 enter A_0 regardless of digit, and thereafter transition by final digit. For m=3 a positive first digit enters A_0 directly.

For power 2^(N+1), only A_1 outputs one. This outputs one exactly at odd addresses >=N+1. For the nondyadic extremizer, change only t_1's output to one (m>=4). It is reached only by address 1, since I loops on leading zeros. The actual seed (2^(N+1)-2)/3 takes one even step, one odd step to 2^(N-1), and follows exactly this modified tape.

For odd extremizer, complementary persistent outputs A_0=1,A_1=0, and enter A_1 at length m-2 instead. Set I's output to one and transient outputs zero. This gives one at address zero and at every even address >=N. The actual seed (2^N-1)/3 reaches 2^(N-1) in one odd step, verifying the tape. For m=3 this seed is 1. Thus isolated marked outputs cost no extra state at these extrema.

## Three archive mechanisms

* [Session 209 paired-black Hamilton leaf spectrum](https://github.com/eliottcassidy2000/math/blob/b81bb356ff8589a18ff54748c0a0fdd4490131a7/session209/leaf-spectrum/PROOF.md): ordered SCC words in {1,3} retain the sequence behind their Hamilton multiplier. Here reverse words retain order behind 2^T/3^k; moving the single odd mark from i to j changes the integer by (2^i-2^j)/3 even though the multiplicative part agrees.
* [Session 198 singleton reassociation defect](https://github.com/eliottcassidy2000/math/blob/b81bb356ff8589a18ff54748c0a0fdd4490131a7/session198/source-pair-reassociation/singleton-defect/PROOF.md): moving a physical singleton birth across a symmetric source-pair form leaves a rank-two alternating defect. Our repositioning defect is the literal signed carry above, so the named inverse move cannot be traded across a doubling with no correction.
* [Ferrers checkerboard defect and polygonal resonance](https://github.com/eliottcassidy2000/math/blob/b81bb356ff8589a18ff54748c0a0fdd4490131a7/05-knowledge/results/kaczynski_disk_exact_ferrers_matching_polygon_parity_resonance_20261211.md): opposite-parity and same-parity slopes select different signed boundary contributions. Here the (T,j) triangular board is legal exactly on j=T+1 mod 2, since 2=-1 mod3. The two maximizers sit on different parity-selected rows T=N and T=N-1. Exact residue-boundary analogy, not a matching-theorem transfer.

## Replay and boundary

Integer forward iteration checked every explicit odd and nondyadic extremal tape for m=3,...,14 through N+16 positions. This agrees with the small periodic-tail censuses. The general theorem concerns the known alternating-tail basin; it does not rule out hypothetical other cycles, nonperiodic tapes or unbounded DFAO complexity.
