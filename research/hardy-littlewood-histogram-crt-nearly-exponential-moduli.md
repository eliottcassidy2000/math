# Exact digit histograms mix modulo nearly exponential moduli

The [marked fixed-histogram CRT theorem](https://github.com/eliottcassidy2000/math/blob/fbf4449433855ead2fcb53d17de1c1c1c9e1bd66/research/hardy-littlewood-fixed-digit-histograms-marked-crt.md) uses a pointwise Fourier bound and summation over all characters to obtain relative uniformity through exp(c sqrt(k)). Counting the characters with sparse expanding-orbit carries improves the modulus range to **exp(c k/log k)**, with the entire histogram and the suffix still fixed.

Fix base b, δ>0, and a block of k digits with prescribed histogram having at least δk copies each of 0 and 1. Choose a uniformly random permutation, and attach any fixed suffix (a fixed leading digit can likewise be kept outside the permuted block). Let m be coprime to b, g=gcd(m,b−1), and n=m/g. Only the deterministic residue coset modulo g is possible. For every a on that coset, uniformly in the histogram and the fixed digits,
```
Pr(N=a mod m) = (g/m) [1 + O(exp(−c k/(1+log n)))]
```
provided log n ≤ c' k/log(k+2), for sufficiently small constants depending only on b and δ. No prime weights are used.

## 1. Contraction by the number of active swaps

For frequency h mod m let η_i=h(b−1)b^(r+i)/m mod 1, with r the fixed suffix length. A swap of 0 and 1 in upper positions i,i+1 gives that phase. Call a position active when the distance of η_i from an integer is at least ε=1/(2(b+1)). If G positions are active, greedily keep disjoint neighboring pairs and trim the bank to ≤δk/4 pairs. This retains at least a constant fraction of G, except for bounded k which can be absorbed into the constant. Conditional on the unordered pairs and the other digits, every retained {0,1} pair has a fair order. Revealing those unordered pairs sequentially spends at most δk/2 of either digit before any reveal, so each pair has conditional probability at least a fixed positive constant of being {0,1}. Its Fourier contraction is at most cos(πε). Thus the modulus of the full Fourier coefficient is at most exp(−c₀ G). The argument is unchanged by its fixed suffix phase.

## 2. Count characters by carry sparsity

Take representatives η_i in [−1/2,1/2), and L=ceil(log_b(n+1)). In an orbit segment of L transitions the integer carries t_i=bη_i−η_(i+1) have bounded alphabet depending on b, and t_i=0 whenever neither endpoint is active. Consequently if s of the L+1 positions are active, at most 2s carries are nonzero. A carry word determines η_0 to an interval of length b^(−L)<1/n, so contains at most one of the n frequencies on this grid. In particular for s≥1 the number of possible frequencies is bounded by (C_b (L+1)^2)^s, by choosing nonzero carry positions and values. The all-inactive word gives only frequency zero: all carries vanish and |η_0|≤1/(2b^L). This is the step that avoids paying a factor m for the sparse modes.

## 3. Sum over the orbit blocks, not the individual bound

Split the k−1 adjacent swap positions into J=floor((k−1)/(L+1)) blocks of L+1 positions. The active count in each block is an identical function of the starting frequency multiplied by the corresponding power of b. These multiplications permute the grid modulo n. Let s(h) count the active positions in its first block. Hölder across the J blocks bounds the sum of absolute Fourier coefficients over the nonzero effective frequencies by
```
Σ_(h≠0 mod n) exp(−c₀ J s(h))
 ≤ Σ_(s≥1) [C_b (L+1)^2 exp(−c₀ J)]^s.
```
For J larger than a constant times log(L+2) the sum is O(exp(−c₀ J/2)). The asserted modulus bound ensures that inequality. Fourier inversion on the coset then gives the relative estimate. Equivalently, the g original modes corresponding to one effective frequency have identical magnitudes, and the g deterministic modes sum to the main term g/m.

For a fixed suffix absorbing the +2 carry, this applies to the same exact upper-histogram fibers and two named prime-power marks as the original CRT theorem, now for combined modulus exp(c k/log k). In particular, one may sum the relative estimate over any admissible collection of residues without losing its uniformity. It remains an integer-carrier statement: this argument neither handles the prime-weighted two-point average nor proves the Hardy–Littlewood triangle deficit.
