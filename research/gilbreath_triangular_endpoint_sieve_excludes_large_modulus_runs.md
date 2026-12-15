# A triangular prime sieve excludes long modular runs simultaneously for all large moduli

**Unconditional, actual consecutive primes.** Fix \(A\ge1\) and \(b\ge0\). Put \(L=\log X,\ \ell=\log L,\ H=\lceil\ell^A\rceil,\ D=\lfloor c\ell/\log\ell\rfloor,\ r=\lceil\ell/\log\ell\rceil,\ T=\ell^b\), with \(c>0\) a sufficiently small fixed constant. There is \(B=B(A,b)>b\) such that, for a proportion \(1-O(1/\ell)\) of prime starts in \([X,2X]\), the next \(H\) full gaps have this property:

> In any row \(d\le D\), there is no run of \(r\) consecutive cells all at distance \(\le T\) from one residue class \(a+q\mathbb Z\), for **any integer modulus \(q\ge\ell^B\) and any residue \(a\bmod q\)**.

In particular the control is simultaneous even if the modulus and residue are chosen after viewing the window. The same form of result holds for half-gaps by doubling all heights, tolerance, residue and modulus. It gives a location-dependent almost-everywhere run bound for moduli starting at a power of **log log** \(X\), not a power of \(\log X\). It does not treat fixed small odd primes, constant parity runs, the maximum gap conjecture, or the prefix starting at 2.

## One saving per cell, not one per tape

In a depth-\(d\) row the consecutive run of \(r\) cells uses \(d+r+1\) consecutive prime sites. Mark the \(r\) different rightmost sites of those cells. In left-to-right order, the dependence is triangular: a cell does not see any later marked variable. After fixing its unmarked sites and earlier pivots, as a function of its own rightmost prime coordinate it is a chain of \(d\) absolute values with at most \(2^d\) affine pieces, each of slope \(\pm1\). This is the [endpoint observation](https://github.com/eliottcassidy2000/math/blob/57d67e95a184de2238725c2a5723f09770bb82b6/research/gilbreath_same_row_endpoint_sieve_depth_loglog_over_thirdlog.md), applied \(r\) times to the *same* packet, not to independent prime experiments. In an offset box \([0,Y]\), summing lengths of the pieces shows that at most \(O((T+1)(Y/q+2^d))\) choices of this pivot hit the forbidden band. The bound is uniform over all earlier choices and all integer \(q\), with no determinant loss since the slopes are units. Choosing the pivot variables successively therefore multiplies these \(r\) bounds.

Take \(Y=\lceil H L\ell\rceil\); long spans discard only \(O(1/\ell)\) of starts by the original [mean-span argument](https://github.com/eliottcassidy2000/math/blob/ea5d3b9c7d86b37cb1d3c2b12fa1cb766d5f3408/research/gilbreath_true_prime_coarse_mesh_growing_depth_uniform_sieve.md). Include the block-start prime as the zero anchor, which is either the first site of the run stencil or an extra site to its left. Write \(k\) for the resulting size, \(d+r+1\) or \(d+r+2\). No pivot is the anchor. For fixed \(q,a,d\) and anchor type, counting in the whole offset box gives an upper bound
\[
 (Y+1)^{k-1}\left(C(T+1)\left(q^{-1}+\frac{2^d}{Y+1}\right)\right)^r
\]
for eligible ordered tuples, since the other \(k-1-r\) sites were free. The rank of the leftmost selected site within the window need not be stored: the offset tuple already records its position relative to the anchor. Every candidate located on an actual consecutive-prime window is included in this count.

## Pay for all moduli and all left endpoints

For \(q\le2Y\) sum over at most \(O(Y^2)\) modulus/residue pairs. Since \(2^D/(Y+1)\le L^{-1+o(1)}\), the per-pivot factor, uniformly over \(q\ge\ell^B\), is \(O(\ell^{b-B})\). Each \(k\)-tuple has at most \(O(X\exp(-k\ell+O(k\log\ell))+X^{1/4})\) prime translates by the [uniform Bonferroni–CRT lemma](https://github.com/eliottcassidy2000/math/blob/ea5d3b9c7d86b37cb1d3c2b12fa1cb766d5f3408/research/gilbreath_true_prime_coarse_mesh_growing_depth_uniform_sieve.md#a-uniform-sieve-for-every-listed-offset-pattern), whose proof is uniform for \(k=O(\ell/\log\ell)\) as in the one-endpoint sweep. This only tests simultaneous primality of the named tuple, so is an upper bound even with consecutiveness required.

Normalize by the number of start primes. The main sum over pairs, depths and anchor types is at most
\[
 \exp\!\big(2\ell+O_A(k\log\ell)+(b-B)r\log\ell+O(r+\log\ell)\big).
\]
Here \(k\log\ell\le(1+c+o(1))\ell\) and \(r\log\ell\ge\ell\). Choosing \(B\) large in terms of \(A,b\) makes this \(O(L^{-1})\), say. The aggregate CRT error is \(X^{-1/2+o(1)}\) after normalization, as even the unrestricted tuple and pair count is \(\exp(O(k\ell))=X^{o(1)}\).

For \(q>2Y\) at most one translate of a band \(a+q\mathbb Z+[-T,T]\) intersects the possible height interval \([0,Y]\) (for large \(X\), \(Y>2T\)). Two heights in that band would be within \(2T\). The earlier ordinary rowwise separation theorem, used with a mesh \(L^\beta\) for any fixed \(0<\beta<1\), excludes this on all but a further \(O(1/\ell)\) of starts, at the stated sufficiently small \(c\).

Compare the [single-read preassigned bank](https://github.com/eliottcassidy2000/math/blob/46634bdaf0b57a087d81adb8db68bb1676a2583e/research/gilbreath_growing_depth_preassigned_composite_modulus_bank_20261215.md) and [bounded-diameter fixed-divisor examples](https://github.com/eliottcassidy2000/math/blob/b829f3cc4dde9a97c3b1fa2291396730b43195e1/research/gilbreath_strict_bounded_prime_windows_with_arbitrary_fixed_modular_runs.md). Here the trade is different: individual bad cells are allowed, but making \(r\) adjacent cells agree uses \(r\) modular prices and funds a union over all possible moduli. For \(q\) fixed, even the ideal per-pivot price \(q^{-r}\) cannot pay the present \(\exp(O(k\log\ell))\) loss. This identifies a remaining sieve bottleneck, not an intrinsic barrier to a better estimate.
