# What a bounded supply of minority sites would force on the primes

**PROVED implication with a cited prime-string theorem.** Let $f_i=(p_i-1)/2\bmod2$ for odd primes starting at 3. Take arbitrarily long consecutive prefixes of these labels. Suppose each admits **some** interval growth from a single anchor gap with total parity minority count $\sum_i K_i\le C$ in the sense of [the chain rank theorem](GILBREATH-CHAIN-RANK.md). Anchor, lengths, directions and number of constant stages may vary freely. Then there is a **fixed power of two** $P$ such that
$$
                  \#\{0\le i<N:f_i\ne f_{i+P}\}=o(N).                 \tag{1}
$$
This conclusion holds on the full sequence of prefix lengths. It also holds for the gap bits by differencing. Conversely a positive upper density of sign disagreements at **each** fixed dyadic lag would force the minimum chain cost to grow without bound. The argument also works after deleting any fixed initial segment.

This uses a different quantifier from agreement in density with a fixed periodic word. A sequence can be constant on successive blocks of growing lengths and change color between them. Its unit-shift disagreement density can be zero even if it stays far from every fixed periodic word. The [prime mismatch theorem](GILBREATH-LOG-MISMATCH.md) gives a logarithmic lower bound, compatible with (1). No positive-density mismatch premise is asserted here.

## Pass to rectangles with a fixed number of columns

Only stages with $K_i>0$ ever modify the interpolant. There are at most $C$ of them. On a subsequence fix their number, and make their starting depths $r_i$ converge bitwise to 2-adic integers. This just means that each residue modulo a fixed power of two stabilizes. Use the interpolation of [equation (3)](GILBREATH-CHAIN-RANK.md#interpolate-a-dyadic-extension) on each such prefix.

Fix a dyadic width $B\ge2$ and write the labels as rows indexed by $u$ and columns $0\le v<B$, with input index $Bu+v$. Pass to a further subsequence for this $B$ as necessary. The interpolation gives two types of summands.

1. All jumps at least $B$ have rows in a single fixed binary subspace $V_B$ spanned by at most $4C$ **horizontal** functions. Indeed there are at most $\sum_{K_i>0}(K_i+1)\le2C$ pairs of order and shift residues after merging endpoints. Each pair has two carry gates. The generators are the low submask test
   $$
                1[j\subseteq ((v+A)\bmod B)]
   $$
   restricted to one of two complementary intervals. Here $j$ is $r_i$ or $r_i+1$ modulo $B$. These finite choices stabilize on a further subsequence.
2. For each contributing stage the smaller jumps together use at most four **vertical** vectors $u\mapsto\binom{u+g}{k}\bmod2$, times arbitrary horizontal vectors. This is the four-dimensional estimate in the same proof. The anchor has degree at most one and is constant in $u$ for dyadic $B\ge2$. The horizontal factors here may also be fixed along a further subsequence.

The crucial asymmetry is that the first type needs no control in $u$. In the quotient by $V_B$ it vanishes. For the second type take a diagonal subsequence so all vertical vectors converge pointwise, and all their shifts $g$ and orders $k$ converge bitwise.

## Why the quotient vanishes in density

Here is the [Lucas compactness argument](../../../research/hardy_gilbreath_prime_signs_escape_every_bounded_lucas_pulse_bank_20261214.md) for the needed orientation. If the limiting $k$ has infinitely many ones, each additional prescribed bit halves the allowed density of $u$. The limiting vertical vector is supported on a density-zero set. Otherwise its low-bit test is fixed and periodic. At two fixed sufficiently late indices $u,u'$ passing this test, choose a high dyadic cut so that addition to the limiting shift generates the same carry across that cut for both indices. This is possible since the distance of the truncated shift to the next cut tends to infinity, or is eventually a fixed positive distance in the case of a negative ordinary integer. In the latter case take both indices beyond that distance. All high tests on the approximating sequence now have identical inputs at the two indices, since the two indices are smaller than the cut and the low shift has stabilized. Thus on the tail the limit is either zero or the specified periodic test.

The actual infinite row sequence modulo $V_B$ is therefore eventually periodic outside a set of row indices of density zero. To see that the periodic part is identically zero, let $Q$ be its period. By [Maynard, Theorem 3.3](https://arxiv.org/pdf/1405.2593#page=3), at modulus four a positive lower proportion of starting prime ranks begin a string of at least $(Q+2)B$ consecutive labels $f=0$. All parameters here are fixed. The first $Q$ complete aligned rows in such a string are zero. A density-zero set of exceptional rows can spoil only a density-zero set of these starts, since each such row meets only a bounded number of these fixed-length strings. Choose one late unaffected string. It covers a full period of the quotient, proving the claim. Thus for **each** fixed $B$ almost every actual row belongs to $V_B$.

## Now increase the width

The finite list of 2-adic limits of $r_i$ and $r_i+1$ was fixed **before** varying $B$. Choose a single dyadic $P$ larger than all of those limits that are nonnegative ordinary integers, using $P=1$ if there are none.

For $B$ sufficiently large each generator with such a finite mask is $P$-periodic on its unrestricted low bits. Intersecting with one carry gate produces at most $2P$ internal disagreements at lag $P$. For every other limit the low mask $j$ has a number of ones tending to infinity as $B$ increases. Its generator has at most $B\,2^{-\operatorname{popcount}(j)}=o(B)$ ones, uniformly in the shift and gate. Therefore every member of $V_B$ has $o(B)$ disagreements within the row, uniformly as $B$ increases. The at most $P$ cross-row comparisons cost another $P/B$ in density.

First take the upper density in $N$ at this fixed $B$, ignoring its density-zero exceptions. Then let $B$ grow. This proves (1). There is no exchange of a growing block length with the fixed-length prime-string input.

**OPEN.** One possible arithmetic target is now to exclude (1) for all fixed dyadic lags. Another is to use the actual sizes of the repeated positive heights so that even a sparse set of lag disagreements forces many separate losses. Divergence of the number of minority sites alone would still give no comparison with the maximum gap.
