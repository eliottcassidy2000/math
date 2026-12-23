# Odd ternary resonance depth: raw-cube count is a functional-graph transfer, not exponential search

Extends [the raw cubic binomial-fiber decomposition](https://github.com/eliottcassidy2000/math/commit/3a4f013c002bdec8046cff2015c669734620ffad). For r=3k with k odd, the entire number of distinct raw cube moments reduces to an O(k)-operation integer transfer along a genuine outdegree-one graph. No enumeration of chirality patterns is necessary.

For fixed chirality pattern, at each j in Z/k exactly ONE endpoint relay is even: the left when j is even, the right when j is odd. Only one case loses any local outputs: that endpoint and the middle are both chiral while the physical relay is nonchiral. In this hot case the ratio of distinct outputs to inputs is 7/8 (the three-bit 8-to-7 seam); otherwise it is 1. Thus after summing over all patterns the total distinct count is the following integer partition sum:
```
D(3k) = sum_{z_j in {0,1}³ for all j} product_j (8-H_j)
H_j = z_j[0 if j even else 2] * z_j[1] * (1-z_{f(j)}[p(j)])
i(j) = 3(j+(j mod 2)k)/2
f(j) = i(j) mod k;  p(j)=floor(i(j)/k).
```
Indeed for each fixed pattern the count is 2^(3k) product (1-H_j/8), and 2^(3k)=8^k cancels every local denominator. The three bits z_j indicate chirality at j,j+k,j+2k. Each outgoing edge requests the physical relay bit p(j) of its parent. Each target's arriving edges request distinct bits: i(j) runs over the k multiples of3 in [0,3k). The functional graph f(j)= (3/2)j mod k is the exact same affine doubling/ternary arithmetic motif as the user's odd modular tables (not a Collatz equivalence).

## Exact graph compiler

Peel vertices of indegree zero. For a noncycle vertex j send its parent the two-entry message
```
m_j(b) = sum_{z in {0,1}³}(8-z_endpoint*z_middle*(1-b))
                              product_{child c} m_c(z[p(c)]).
```
Iteratively multiply all existing child messages. After peeling, each remaining component is a directed cycle. At each cycle site j let q be the physical bit requested by its predecessor. Form the 2x2 matrix
```
T_j[a,b] = sum_{z:z[q]=a} (8-z_endpoint*z_middle*(1-b))
                        product_{noncycle child c} m_c(z[p(c)]).
```
The cycle contributes trace(product of T_j in arrow order). Multiply the contributions of every cycle. This is an exact proof by finite summation and conditional independence, with at most 8 terms per message or matrix entry and at most 3 incoming edges. It applies for every odd k, including multiples of3 with genuine rooted trees.

When gcd(k,3)=1 there are no trees, and only TWO matrices:
```
A = [[32,32],[30,32]]  if predecessor's bit is selected endpoint or middle
B = [[31,32],[31,32]]  if it is the unused endpoint.
```
A rank-one B separates every run of A. A has eigenvalues 32±8sqrt15 (about 62.98386677 and 1.01613323), B has eigenvalues 63,0. A cycle with at least one B has trace equal to product of f_l over successive A-runs of length l, where f_0=63, f_1=3968, f_(l+2)=64 f_(l+1)-64 f_l. A pure-A cycle of length d gives lambda_+^d+lambda_-^d. Thus this is a closed multiplicative expression read directly from the arithmetic cycle decomposition. It is not the same as a generic weighted graph enumerator.

## Exact outputs

Integer transfer independently reproduces k=1,3,5 and reaches much farther:
```
k=7  (r=21) 3997440409600
k=9  (r=27) 15865840985702400
k=11 (r=33) 62939275261529554944
k=13 (r=39) 249680103914113071054848
k=15 (r=45) 991230207582484925566156800
k=25 (r=75) 974310520739744930417517447988207198352179200
```
At k=101 (r=303) the count is 182 digits, at k=1001 (r=3003) 1802 digits, both obtained without any pattern enumeration; their proportions of the 4^r graph types are approximately .2035899194 and 1.22e-7. All arithmetic is BigInt except display rounding. The number of arithmetic operations is linear in k (integer bit complexity includes the growing result length).

Roots:
- [Cyclic wheel private holes](https://github.com/eliottcassidy2000/math/commit/b163d3cf4367fafbef31d726fddb3ebcb70063f9): named cycle seams become exact component factors.
- [Collatz graft convolution](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard-collatz-critical-graft-cyclic-convolution-fiber-amplification-fence.md): affine arrow plus local branch memory.
- [Ternary holonomy gauge and fixed gluing](https://github.com/eliottcassidy2000/math/commit/7cec2fa6f7d0e74f11d1819cf321c4a64ffcc064): spanning tree transport vs cycle flux, here directly read as a trace over a two-state boundary.

This finishes the odd-k aggregate count in linear arithmetic operations; even k can have two active relays from one group and needs a different branching transfer. No claim about full A000568 or Collatz.
