# Two independently adjustable moves on the same fixed-cycle tournament

2026-12-02. Second overnight pass. The [fixed-cycle gain compiler](../path_cycle_arc_gain_spectra_20261202/README.md) supplies each of the two [automorphic gain streams](../automorphic_grh_tournament_chern_20261202/README.md) on its own board. Can we make two responses commute on one board, in the stronger sense that the numerical gain of one is unaffected by applying the other first? There is a sharp single-apex obstruction for one-arc or separated moves, and an explicit way around it using reflection. Every one of the four boards has exactly one spanning directed cycle.

## One formula and a no-go result

Let the spine be the transitive tournament on indices 0,...,L. Add an apex a and encode a→i by the bit b_i=1. Fix b_0=1 and b_L=0. Paths are counted by
\[
 H(b)=1+\sum_{i<j}w(j-i)b_i(1-b_j),\qquad
 w(1)=w(2)=2,\quad w(d)=2^{d-1}\ (d\ge2).
\]
This follows from [Grinberg–Stanley](https://arxiv.org/abs/2307.05569): all directed cycles share the apex, so only singleton odd-cycle packs contribute. Choosing the intermediate vertices in increasing order gives the stated even-subset weights. Starting a Hamiltonian cycle at the apex forces it to traverse the entire spine in order; the prescribed first and last arcs make this possible in every board.

For two bundled moves on disjoint bit supports, write their changes as vectors u,v with entries 0,+1,−1. The exact mixed difference is
\[
 H(b+u+v)-H(b+u)-H(b+v)+H(b)
 =-\sum_{i,j}u_i v_j w(|i-j|).
\]
Both single-arc flips in the apex row have nonzero mixed difference. More generally, if every site of u lies to the left of every site of v, with gap g≥2, the sum factors as
\[
 -\tfrac12\left(\sum_i 2^{-i}u_i\right)\left(\sum_j2^jv_j\right).
\]
Neither signed binary sum can vanish: the largest power in each dominates all lower powers. Factoring the smallest power out of each gives a mixed difference of magnitude at least 2^{g−1}. Moving otherwise independent codewords farther apart does not decouple them in this architecture. This says nothing about arbitrary tournaments.

## Interleaving by reflection solves the mixed constraint

Let reflection send i to L−i. If u is odd under reflection and v is even, the mixed sum above equals its own negative. It vanishes exactly, independent of every unmarked bit. A two-contact swap at a mirrored pair and a two-contact double toggle at a distinct mirrored pair therefore give a protected four-state board. Independence is an exact equality of ordinary Hamiltonian-path gains, not just a congruence.

Here is a scalable rectangle with a closed-form inverse. Let m≥1 and L=2m+7. Move A swaps the bits 0,1 at positions m+2,m+5 to 1,0. Move B toggles the bits 0,0 at m+3,m+4 to 1,1. In addition to the endpoint bits and these four pins, allow arbitrary bits at positions k and L−k for k=1,...,m. Set the remaining bits to zero. Read the two flank integers
\[
 X=\sum_{k=1}^m 2^{m-k}b_k,\qquad
 Y=\sum_{k=1}^m 2^{m-k}b_{L-k}.
\]
For this family, the two gains are
\[
 G_A=21\cdot2^{m+1}+14(X-Y),\qquad
 G_B=3\cdot2^{m+2}-6-12(X+Y).
\]
Proof: when every free bit is zero the only ones are at 0 and r=m+5. For A, putting the interior 1 at l=L−r replaces the height 1+2^L−w(r)+2^{L−r} by the corresponding height for l; here sum_{d=1}^n w(d)=2^n for n≥1. For B the two marginal terms sum to 3·2^{m+2}−4 and their joint correction is −w(1)=−2. Turning on the left free bit at k changes G_A by w(r−k)−w(l−k)=14·2^{m-k}. The right counterpart gives its negative. Turning on either changes G_B by −[w(m+3−k)+w(m+4−k)]=−12·2^{m-k}. This derives the formulas without enumerating paths.

Let D=(G_A−21·2^{m+1})/14 and S=(3·2^{m+2}−6−G_B)/12. The exact inverse succeeds iff D,S are integers of the same parity and both (S+D)/2,(S−D)/2 lie in [0,2^m−1]. It then gives a unique pair of flank words. Thus the normalized responses fill a dilated diamond on a parity sublattice, not merely a collection of residue classes. There are 4^m distinct pairs on boards of 2m+9 vertices, with four corners of heights H_0,H_0+G_A,H_0+G_B,H_0+G_A+G_B. The four moves around the rectangle preserve the unique Hamiltonian cycle at every corner. The two changes have disjoint supports; their order independence is reflected in the *gains* as well.

### A common-board compiler for every signed integer pair

Given any integers U,V, choose m with K=2^{m-1}>|U|+|V|. Take X=K+V+U and Y=K+V−U, which lie in the required bit box. Then the literal responses are
\[
 G_A=21\cdot2^{m+1}+28U,\qquad G_B=-6-24V.
\]
Thus **every** rounded pair of arithmetic gains can use a single board with two exact, independently readable affine channels. The correction for B is the same at every board size; A's known offset depends only on size. The number of vertices is O(log(2+|U|+|V|)), and if m is chosen minimally then boundedness of board order is equivalent to boundedness of both inputs. The [local rank stencil](../bsd_local_disk_rank_stencil_20261202/README.md) takes exactly the same input after this integer decoding, with no new rounding error. This replaces two boards per observation by one board, but each channel now requires two coordinated reversals.

## What this does and does not synchronize

Each pair can carry its own periodic sign by reading the forward or backward edge of the rectangle. On a positive shortcut Collatz two-cycle this sign is internal to the visited state; on the known odd negative cycles the alternation still needs a double cover, as in the [central-rank note](../bsd_signed_collatz_tournament_resonance_20261202/README.md). This gives actual common boards for all integer pairs after calibration, but is not a tournament realization of the Collatz update on integers.

The linear rescaling and offsets affect a BSD readout. One can subtract offsets and recover D,S using exact gain readouts; this is not a direct embedding of the arbitrary rounded real and imaginary streams with raw one-arc gains. The inverse also leaves no freedom within this pinned family to specify H_0 after choosing both gains, and the permitted pairs have congruence and size restrictions. So the rectangle is a common-board construction, not the missing absolute Chan–Pak selector. Nor does the rectangle preserve prime-by-prime Euler factors: responses add, whereas distinguishing those factors requires a separate multiplicative structure or marked transfer operator.

Replay: node replay.js independently counts ordinary Hamiltonian paths and cycles at all four corners through m=2. It also tests the exact inverse and reflection cancellation at larger m using BigInt arithmetic.
