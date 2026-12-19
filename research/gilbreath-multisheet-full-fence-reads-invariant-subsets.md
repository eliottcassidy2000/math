# A single multisheet fence can read invariant subsets

[Euler's multisheet trace](https://github.com/eliottcassidy2000/math/blob/6b22cfa93f2d809e5bb8d1d995564613371f2543/research/euler-wheel-multisheet-permutation-trace.md) uses one prime per color. It reads only the number of fixed sheets and, beyond two sheets, gives no fully guarded phases: there are too few primes to hit all holes. **Replicate each color exactly half as many times as there are sheets.** The whole-fence probability now reads fixed half-subsets instead of fixed points, in a single seam traversal.

## Exact construction and formula

Use c=2r sheets and k≥3 cyclic layers, with a seam permutation σ. The k colored banks are perfect matchings between successive layers (identity except for σ on the seam). At each layer color use r separate selected primes, all greater than the number 2rk of holes. Each selected prime assigns a common nonzero residue to each of that color's matched pairs, and distinct nonzero residues to all pairs and unmatched holes. Mark 0. Put all holes in the mark residue at every other prime of the finite cutoff and realize these assignments by CRT as in the [two-sheet predecessor](https://github.com/eliottcassidy2000/math/blob/71805a923d531f68110fea20e47fc3e7392a2281/research/gilbreath-wheel-pure-order-ties-by-twisted-colored-cycles.md). Conditional on the mark surviving, the selected prime has p−1 equiprobable safe values.

There are exactly rk selected primes, and each can guard at most two holes. **To guard all 2rk holes, each prime must choose one matched pair and all chosen pairs must be disjoint.** Therefore the successful phases are exactly perfect matchings of the layered graph which take r edges per color, together with a bijection from the r named primes of the color to its r edges.

Let A_i be the subset of the c sheet names emanating from layer i in a successful matching. At ordinary transitions the next A is the complement of the current A, since each vertex can be touched by only one edge. At the seam include σ as well. Thus the allowed initial A are the r-subsets satisfying σ(A)=A for even k, or σ(A)=A^c for odd k. Each determines the whole matching. In particular
```
 P(fully guarded | mark survives)
   = (r!)^k · #{A⊂[2r]: |A|=r, σ(A)=A if k even, else σ(A)=A^c}
     / ∏_(selected p)(p−1).
```
The mark-safe phase factors for the inactive primes cancel. The formula is exact at the chosen finite cutoff and makes no claim about prime windows.

## Four sheets already separate equal fixed-point counts at complete coverage

Take k even, r=2. A four-cycle and (12)(34) both have zero fixed sheets, so Euler's one-prime-per-color survivor laws agree. Here the four-cycle has no invariant two-subset, while the two-transposition seam has exactly two, its two cycle supports. Therefore this fully guarded probability is 0 versus 2^(k+1)/∏(p−1). For k odd the same two seams yield respectively two and four complementary two-subsets, a different marked test. For any permutation, odd-k complementary half-subsets exist iff all its cycles have even length, in which case each cycle has two alternating choices and the count is 2^(number of cycles).

This is an exterior-*set* trace (unsigned): a single traversal on r-subsets can distinguish seams invisible on single sheets. In the marked [observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), increasing the physical register changes what the trace acts on; it does not simply extract the missing information from Euler's original count law. The saturation argument is also a concrete instance of the ordering constraints in the [Gilbreath buffer bridge](https://github.com/eliottcassidy2000/math/blob/c8c4ae32586a4c16e9b75e3a6c8ebb78eef553ec/research/gilbreath-bridge-precedence-needs-no-early-return.md): enough capacity by itself is only sufficient when the selected named moves really fit together.

## Recover the whole cycle type without powering the seam

For an arbitrary c-sheet σ, let I_j count invariant j-subsets. To read I_j for j<c/2, adjoin one disjoint cycle of length c−2j, making 2(c−j) sheets in total. Use the even-layer full-fence test on its half-subsets. An invariant half-subset either omits the entire padding cycle and takes c−j original sheets, or includes that cycle and takes j originals. Complementation on the original sheets equates these two counts; the result is 2I_j after removing the explicit normalization. For j=c/2 just use the original permutation. Hence finitely many one-return full-fence tests recover all I_j, using complement symmetry for larger j and I_0=1. The identity Σ I_j z^j=Π_l(1+z^l)^(number of l-cycles) recovers the cycle counts by comparing successively increasing powers. Euler's powered first-sheet trace and these padded single-return subset traces retain the same classification in two different physical registers.
