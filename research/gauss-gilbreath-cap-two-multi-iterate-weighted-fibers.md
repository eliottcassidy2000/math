# Exact multi-iterate integer fibers at cap two for arbitrary binary control

Use moving old-strip coordinates. At time t the chosen boundary b_t is 0 or 1, and the row update is y_i=|x_i−y_(i−1)| with y_0=b_t. Fix the initial parity word p and allow all cap-two entrances with this parity: odd sites are forced to 1, and each even site independently chooses 0 or 2. Split the even sites into their maximal initial runs.

For any prescribed finite binary boundary word, an initial even run either survives throughout or is erased. A run survives a given step exactly when the incoming updated parity at its first site is zero. At time T, **exactly the cells of surviving initial runs independently carry 0/2 choices**. Every other even cell is zero; every odd cell is one. If E is the number of initial even sites and L the sum of the lengths of the surviving initial runs, the image has exactly 2^L points and **every one has exactly 2^(E−L) preimages**. More generally, for any correlated family of entrances of the fixed parity, the image is in bijection with its joint projection onto the surviving run coordinates. It is not a product of their separate marginals.

## Proof

The parity update is ordinary prefix XOR. On any even run of the *input* parity the output parity is constant. If it is one, the entire run outputs 1. If it is zero, divide all even heights by two: the output on the run is the prefix XOR of those binary inputs with the entering binary value. That entering value is always zero at the left end of a maximal even run whose output stays even. Indeed at the left boundary the only even option is b_t=0; at an interior run the preceding input is 1, and a transition from odd updated parity to even at that predecessor computes |1−1|=0. A surviving run's immediate right neighbor, if present, is odd both before and after the step, so neither information nor a 2 passes its right endpoint. A surviving initial run can acquire extra even cells to its left, but they carry zero heights unless independently supported. No earlier initial run can feed into it: the earlier run has its fixed odd right separator as long as it survives, and erased runs contribute nothing. Thus surviving initial-coordinate blocks are carried by invertible within-run prefix XOR; outside them the even height is zero. This proves the image and the uniform fiber size. Recovering the old parity by adjacent XOR shows that distinct initial parity words never share outputs for the same boundary.

## The exact read remaining in a partially cooled word

At each time the output bit at any specified site has coefficient one in the newest boundary bit. Hence for each initial run there is exactly one length-T boundary word that keeps it alive, obtained by successively forcing its new first bit to be zero. Put each such word in a trie, weighting it by the run length. For a chosen boundary word the exact integer information in the final full edge equals the total weight in its leaf, in bits for the uniform entrance family. A missing leaf fully cools the edge. When not all leaves are missing, a minimum-weight leaf gives the exact optimal partial compression, not merely the smallest number of surviving runs. The corresponding physical positive half-gaps can be chosen from 1 and 2 after the first launch, since the deepest new-only bit has coefficient one in the newest gap parity and is binary thereafter. This does not supply an allowed consecutive-prime launch.

For the special boundary (1,1,1,...), [Riemann's exact image-language](https://github.com/eliottcassidy2000/math/blob/39b24ba0866ead840237cfba0e186d4184fdb1a7/research/riemann-gilbreath-cap-two-all-iterate-image-language.md) counts the support after t pushes. If the final even-run lengths are l_j, its dimension is sum_j max(l_j−t,0), so its exact fiber exponent is (# zeros in the recovered initial parity) minus that sum. This upgrades the first-image weighted lift count to every time, specializing arbitrary boundary and preserving a correlated family if needed.

For a small replay, widths through 5 and boundary words through length 4 can be exhaustively grouped by initial parity. For each group check that the multiplicities of all outputs are equal and equal to 2^(E−L). The following pseudocode defines the entire test:
```
for initial parity p, boundary w:
    runs = maximal zero intervals of p
    for b in w:
        p = prefix_xor(b,p)
        runs = [run for run in runs if p[run.start]==0]
    L = sum(len(run) for run in runs)
    histogram = count_actual_integer_outputs(w, all cap-two lifts of initial p)
    assert len(histogram)==2^L and all counts are 2^(E-L)
```
Inputs: [weighted first-image lifts](https://github.com/eliottcassidy2000/math/blob/dce59a63fb286f48e2407fe8e201d72ab3fcf17f/research/erdos-gilbreath-first-image-weighted-lift-spectrum.md) and Euler's run-survival trie observation. Atlas lenses: [the hidden overlap bit](https://github.com/eliottcassidy2000/math/commit/81291d93b96f67da9c1a5de15e47919a8fa4e5e3), [the distinction between exact and noisy traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md), and [shared witness preservation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md). No statement here assumes every prime trajectory remains in cap two.
