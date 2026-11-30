# Which odd cycles make the six prescribed heights?

**PROVED.** In the two-block tournament $F_1(b,e)$, exactly $\lfloor be/2\rfloor$ odd directed simple cycles cross between the blocks, for every pair of positive integers $b,e$. Counting the internal cycles as well gives the entire packing polynomial. Each cycle in this inventory is primitive because it is vertex-simple. The vertex marks in the square-zero zeta construction select this inventory. [Marked zeta and the Hamilton coefficient](../prime_cycles_gauss_chanpak_20261129/README.md) · [Grinberg–Stanley odd-cycle identity](https://arxiv.org/abs/2307.05569)

## The six witnesses

Write $C_L,C_R,C_\times$ for the numbers of odd cycles in the left block, in the right block, and crossing between them. The only possible disjoint pairs consist of one left and one right cycle. Consequently the packing polynomial with weight $t$ per cycle is

$$
 (1+tC_L)(1+tC_R)+tC_\times.
$$

At $t=2$ this equals the Hamiltonian-path count by the Grinberg–Stanley identity. Each row gives the tournament parameters and its packing coefficients. [Original F1 construction](../chanpak_prime_frontier_selector_20261118/join_loads.py) · [Exact checker](marked_targets.py)

| Height | $(b,e)$ | Vertices | $C_L$ | $C_R$ | $C_\times$ | Disjoint pairs |
|---:|:---|---:|---:|---:|---:|---:|
| 613,567,049 | (3, 115822557) | 31 | 1 | 44,349,896 | 173,733,835 | 44,349,896 |
| 4,294,969,343 | (73, 37888599) | 35 | 34 | 11,080,446 | 1,382,933,863 | 376,735,164 |
| 4,294,969,319 | (1, 3778810044) | 34 | 0 | 258,079,637 | 1,889,405,022 | 0 |
| 30,064,785,233 | (1, 21256812458) | 37 | 0 | 4,403,986,387 | 10,628,406,229 | 0 |
| 34,359,740,407 | (1, 20223111347) | 37 | 0 | 7,068,314,530 | 10,111,555,673 | 0 |
| 240,518,182,849 | (1, 196920560356) | 40 | 0 | 21,798,811,246 | 98,460,280,178 | 0 |

For the last pair, $s=34{,}359{,}740{,}407$ and $7s$ each have $b=1$. In each tournament every odd cycle passes through the right root. The two heights result from $17{,}179{,}870{,}203$ and $120{,}259{,}091{,}424$ individual odd cycles respectively, with no disjoint pairs. In the first pair, both roots carry internal cycles, so the disjoint-pair coefficient contributes at both heights.

## The two roots and the length polynomials

For positive $k$, the canonical block has ordinary vertices $0,\ldots,n-1$, with $n$ the bit length of $k-1$. Direct their arcs from larger to smaller index. Its root beats $i$ precisely when bit $i$ of $k-1$ is set. The right block is canonical with parameter $e$ and root $y$. The left is the converse of the canonical block of parameter $b$, with root $x$. Every between-block arc goes from right to left apart from $x\to y$. After deleting $x,y$, the ordinary vertices form a transitive tournament in right-descending then left-ascending order.

Every internal cycle uses its own root. In the canonical block a cycle following the root begins at a set bit $i$, ends at a lower unset bit $j$, and uses any subset of the intervening indices in descending order. Taking the converse reverses every cycle and preserves its length. Thus the internal simple-cycle polynomial on either side is

$$
 I_k(z)=\sum_{i>j:\ (k-1)_i=1,\ (k-1)_j=0} z^3(1+z)^{i-j-1}.
$$

Here $(k-1)_i$ denotes bit $i$, and indices are nonnegative.

Every crossing cycle uses $x\to y$, the unique arc going from left to right. Cutting there leaves a path from $y$ to $x$ through a nonempty subsequence of the transitive ordinary vertices. The right subset is empty or has a largest index beaten by $y$. The left subset is empty or has a largest index beating $x$. On the respective sides those are exactly the set bits of $e-1$ and $b-1$. For a chosen largest index $i$, the other elements form an arbitrary subset of the $i$ lower indices. Hence define

$$
 F_k(z)=1+\sum_{i:\ (k-1)_i=1} z(1+z)^i .
$$

The crossing polynomial is $z^2(F_b(z)F_e(z)-1)$. The subtraction excludes two empty subsets since $y\to x$ is absent. Each permitted pair gives exactly one cyclic order when rooted on the seam. At $z=1$, $F_k(1)=k$. At $z=-1$, only bit zero can contribute, so $F_k(-1)=[k\text{ odd}]$. Extracting the odd part gives

$$
 C_\times=\frac{be-[b\text{ odd}][e\text{ odd}]}2
          =\left\lfloor\frac{be}{2}\right\rfloor .
$$

These formulas also cover $b=e=1$, when there are no cycles. A mixed cycle meets every other odd cycle through at least one of the roots. Internal cycles on opposite sides have disjoint supports. This proves the packing formula above, including the exclusion of triples.

**FINITE-EXACT controls.** Run `python3 marked_targets.py` from this directory. For all 64 pairs $1\le b,e\le8$, the checker enumerates every simple directed cyclic order up to rotation in the literal tournament, compares every length coefficient, counts all disjoint pairs, and enumerates Hamiltonian vertex permutations. For each of the six larger witnesses it checks the sums of odd length coefficients by a separate parity recurrence on the actual adjacency rows and verifies the stated height. The six witnesses certify their prescribed heights. General coverage of the prime and seven-times-prime targets remains open.
