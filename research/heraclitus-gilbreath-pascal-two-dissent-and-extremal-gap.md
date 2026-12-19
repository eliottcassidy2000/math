# Two dissenting Pascal paths and the exact near-extremal gap

In Hardy's [one-dissent theorem](https://github.com/eliottcassidy2000/math/blob/870bba57c7d45486d3586127d6c0949ec408c1b0/research/hardy-gilbreath-next-pascal-coefficient-single-path-dissent.md), exactly two paths can be the sole dissenter for a rectangle with both sides at least 2. Here the signs are free strict comparison signs, not the signs of actual prime windows. Let a≤b, M=binom(a+b,a), and let K be the smaller of the positive and negative path counts.

**For a≥3**, exactly one minority pair can occur: the two boundary paths together. Its probability is 2^(−ab), the same as unanimity. In fact there is a forbidden band: K cannot be 3,4,…,a−1. For a=2<b exactly three minority pairs can occur, each with probability 2^(−2b). For a=b=2 the corresponding factor is seven, and the ratio can be checked on the four diamond bits. For a=1 the paths are independent and the ordinary folded binomial law applies.

## Why a thin minority suppresses almost all local sign swaps

A diamond rooted at (i,j) pairs paths differing only in the order of one horizontal and one vertical step. Its number of disjoint pairs is
```
binom(i+j,i) binom(a+b−i−j−2,a−i−1).
```
If the two interior comparison signs differ then each pair contains a minority path, so this number is at most K. The full diamond-bit array is uniform: on each layer it records relative signs of adjacent nodes along a path, and layers are independent. The relative signs of all paths are determined by this array because adjacent swaps connect the paths. Thus any diamond configuration has probability 2^(−ab) and fixes the path signs up to one common sign.

If both the prefix and suffix are mixed, their lengths L,R are at least two. The pair count is at least LR≥L+R=a+b−2≥a. If just one is mixed, it must contain all of one direction's steps other than the swapped step, and at least one of the other direction, so its length and its binomial are at least a. If neither is mixed, there are exactly two possible roots, (0,b−1) and (a−1,0). Each toggles a single boundary path up to global sign. Consequently whenever K<a only these two diamonds can be nonzero; choosing both gives the unique minority pair. This proves the gap without enumerating signed triangles.

For a=2<b the only extra roots of pair count at most 2 are (1,1) and (0,b−2). Index a path by the two counts u≤v of vertical steps before its horizontal steps. Up to the common sign, (1,0) toggles just (u,v)=(0,0), while (1,1) toggles v≤1, a set of three paths including that corner. At the other end (0,b−1) toggles only (b,b), while (0,b−2) toggles u≥b−1, the other three-path set. The two sets are disjoint for b≥3. Moreover, they cover at most six out of at least ten paths. For b≥4 the six toggles cannot form the complement of a two-path minority because there are at least 15 paths; for b=3 the complement requires eight. So a two-path minority means two toggles in these sets, and can be obtained from both singleton flips or from a singleton XOR its triple at either end. For a=b=2 the neighborhoods overlap; directly evaluating the 16 diamond patterns gives multiplicities 1,2,7,6 for K=0,1,2,3.

A replay over all diamond flags on a≤b≤8 with ab≤16 checked 190,798 arrays, using the parity of the selected cells below each path to obtain relative signs. No statement about prime signs being random is involved.
