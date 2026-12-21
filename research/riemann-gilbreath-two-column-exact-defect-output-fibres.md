# Exact output fibres for a two-column Gilbreath defect

The [graded defect identity](https://github.com/eliottcassidy2000/math/blob/ee1919938729a78c6f69ef22569166036adf6eb7/research/gauss-gilbreath-two-column-graded-defect-source.md) gives a sparse source on any unit-spacing two-column carrier. The source counts sharpen it: at fixed site count n and deficiency h, the number of marked carriers is exactly **binom(n+1,h)**. Each literal depth-three word has a simple product formula for its number of carriers, including all source collisions.

Use increasing half-offsets x_i=s i+b_i, b_i binary and s≥2, for i=0,…,n−1. The two marked slope-s shores are 0 and 1; take the other slope to be s+1. Its shore labels b_i−i are nonincreasing, and the only repeated neighbor labels occur at 01 rises. Denote the number of distinct labels by k and deficiency by h=2k−n. The theorem counts named binary tapes, with slopes and origin fixed, not prime blocks or unmarked charts. Allow 0≤h≤n and h=n mod 2.

Let e_i=1 if b_i=b_(i+1) and 0 otherwise. If E=|e| and R counts 01 rises, then

    E=n−1−2R+b_0−b_(n−1)
     =h−1+b_0−b_(n−1).

A prescribed e determines b up to its starting bit. Exactly one choice is allowed when E=h or h−2, exactly two when E=h−1, and none otherwise. The endpoint requirements are consistent because h and n have the same parity. Summing by E yields binom(n−1,h)+2 binom(n−1,h−1)+binom(n−1,h−2)=binom(n+1,h), with out-of-range binomials zero.

## Fibres and first collision

The literal third row in half-gap units is y_i=e_i XOR e_(i+2). Its linear inverse separates into two parity paths, of lengths m_0=ceil((n−1)/2), m_1=floor((n−1)/2). Choose either inverse on each path, with weights u_0,u_1. Each path can only be complemented. Therefore the number of named carriers for y at deficiency h is exactly

    [z^h] (1+z)^2 (z^u_0+z^(m_0-u_0)) (z^u_1+z^(m_1-u_1)).

The balanced case u_j=m_j/2 contributes with multiplicity two, as it should. This allows a direct inversion from measured literal output and defect count without looping over a single tape.

In the sparse regime **2h < floor((n−1)/2)**, distinct eligible source masks never collide: flipping one full parity path changes at least floor((n−1)/2) coordinates, but two masks of weight at most h differ in at most 2h coordinates. Thus the number of distinct literal outputs is exactly

    binom(n−1,h) + binom(n−1,h−1) + binom(n−1,h−2).

For h=1 this gives n outputs: zero and the n−1 marked nonzero positions of the single source seam. The first possible collision between distinct sources occurs at the first allowed h≥ceil(m_1/2). Indeed, split the shorter path into two complementary supports as evenly as possible and use the same support on the longer path. The common support can be empty at this threshold: the two weights lie in [h−2,h] since the parity adjustment increases h by at most one. At higher h the coefficient formula remains valid, even when the sparse count no longer applies.

The degree count is an exact bridge from the Ferrers deficit count to a two-factor Pascal inverse. It does not assert prime realizations for these tapes, and it does not control the first column anchored at prime 2.
