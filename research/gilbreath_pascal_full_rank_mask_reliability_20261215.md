# Exact count of full-rank tie-depth masks by size

Uses the independently obtained [arbitrary width Pascal rank recursion](gilbreath_pascal_tie_rank_arbitrary_suffix_20261215.md) and [prime-prefix measurements](https://github.com/eliottcassidy2000/math/blob/d1c798ff723c9e35cc28d90686ca90ef55f4c12b/research/gilbreath_any_width_terminal_tie_pascal_rank_digit_recursion.md).

For a board of M=2^k depth residues and suffix width r, let F(M,r;z) sum z^|S| over the masks S whose binary Pascal rank is r. Base F(M,0;z)=(1+z)^M and F(1,1;z)=z. For H=M/2 the exact enumeration is
```
F(M,r;z) = F(H,r;2z+z²)                            (r ≤ H)
F(M,r;z) = (2z)^H F(H,r−H;z/2)                     (r > H).
```
First case: project to the low residues; each occupied pair has two single lifts and one double lift. Second case: each of H pairs must be occupied, and its set of doubles must have full residual rank. A singleton contributes 2z and a double contributes z². Factoring out (2z)^H gives the formula. All apparent denominators cancel. Divide [z^j] by binom(M,j) for exact success under uniform sampling of j depths; evaluate (1−u)^M F(M,r;u/(1−u)) for independent Bernoulli(u) depth marks. Neither is a model imposed on actual prime ties.

The number B(M,r) of minimal-size (r-row) successful masks is always a power of 2:
```
B(M,r)=2^r B(H,r)                                  (r ≤ H)
B(M,r)=2^(M−r) B(H,r−H)                            (r > H).
```
Equivalently its logarithm is the sum, over ℓ=1..k, of the distance from r to the nearest multiple of 2^ℓ. This sums one term min(u,2^ℓ−u) per bit level, where u=r mod 2^ℓ. In particular at width M−1 exactly M masks are minimal and every one works, while at width M/2 only 2^(M/2) of the binom(M,M/2) minimal masks work. Placement matters most near a half-board, and almost not at all one short of a full board.

For example F(8,5;z) = 32z^5+24z^6+8z^7+z^8, so 32 of the 56 five-depth masks pass. This counts masks, not how many actual terminal edges supply them.
