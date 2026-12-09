# Stabilized binary addresses, the table wedge, and a sliding-width obstruction

**Status.** It remains open whether a positive integer can have infinite coefficient stopping time. We give an elementary finite-horizon lower bound on the discrepancy a hypothetical positive survivor must accumulate, and an exact obstruction to substituting finite odd-modulus wedge data for dyadic address stabilization.

This extends [the first-descent phase tree](collatz_stopping_phase_subtree_20261209.md), [the labelled landing budget](collatz_distinct_column_budget_and_order15_20261209.md) and [the finite-order tensor obstruction](collatz_tensor_resolution_and_height_budget_20261209.md). For the distinction between actual and coefficient stopping times see [Rozier–Terracol](https://arxiv.org/abs/2502.00948).

## 1. The two addresses must not be confused

Let T(x)=x/2 for even x and (3x+1)/2 for odd x. The binary address of the seed is read least significant bit first. Eventually zero means an ordinary nonnegative integer. The **parity itinerary** is a separate binary string; its prefix sum o_j counts odd steps. Put α=log_3 2 and P_j=3^(o_j)/2^j. The proposed survivor condition is P_j≥1 at every j, equivalent to o_j≥αj. For j≥1 it is necessarily strict: no positive powers of 2 and 3 coincide.

The affine carry is nonnegative, so for positive n such an itinerary implies T^j(n)≥P_j n>n for every j≥1. The seed 1 is not a survivor (the parity prefix 10 already drops the coefficient). A positive survivor would disprove Collatz. Conversely it is not legitimate to identify finite coefficient stopping time with an actual descent without checking the carry. No universal proof or positive survivor is obtained here.

A general 2-adic address can survive: −1 has parity 111..., but its standard binary address is eventually one, not eventually zero. A positive candidate's actual orbit would have to be nonrepeating. One direct reason is that an eventually periodic parity word gives an eventually periodic actual trajectory, by injectivity of the full parity code ([Bernstein–Lagarias](https://websites.umich.edu/~lagarias/doc/bernstein.pdf)). Such a tail would have affine return ax+b. For it to keep P_j≥1, a≥1; a=1 is impossible, and for a>1 the fixed point −b/(a−1) is nonpositive. Thus a stabilized survivor would have neither a periodic parity tail nor a periodic orbit.

## 2. What the two tilings and one-eighth wedge actually reconstruct

In the [binary clock archive](binary_clock_paley_mahler_20261207/README.md) an n×n binary array splits into its two strict triangles and its n diagonal bits. The triangles are independent orientation choices; absorb the diagonal into spokes from a marked new vertex on one side to get orders n and n+1:

    binom(n,2)+binom(n+1,2)=n².

If instead only free chords of a fixed-path tournament are used, the orders are n+1 and n+2: their free-tile counts are binom(n,2) and binom(n+1,2). Relative to the larger order N, the staircase parameters are N−3 and N−2, not the tournament orders. In the third, [reflexive shared-path chart](third_cover_binary_tilings_20261117/README.md), the diagonal and immediate path entries are already fixed, and both independent tilings have order n. These exact codecs do not preserve the transition law merely by preserving the bits.

For odd modulus Q=2h+1, on nonzero input indices independent negations and transpose recover the whole multiplication table from a≤b in the positive half 1,...,h; the two input signs give the output sign. This marks (Q²−1)/8 cells, exactly the free-chord count for a fixed path on h+2 sites. Use [the wedge readout](micro_macro_descent_atlas_20261205/THE-EIGHTH-WEDGE-AND-THE-CUBIC-COLLATZ-COORDINATE.md) to distinguish two cases. If the exact varying label m=4n+1 is kept, its central square cell 4^(-1) gives the complementary pair (n,3n+1). Its next label is m'=3^b(m+1)/2 for b the current parity. This is a faithful recoding of the seed, not a height theorem. Keeping the labels only modulo a fixed family of odd integers is strictly weaker.

Precisely, for any compatible prescribed residue data modulo finitely many odd moduli (combine as r mod Q), and any length-k parity word w, there is a positive integer n≤Q·2^k with n≡r mod Q realizing w. Each parity word specifies one residue mod 2^k, and this is CRT. For the all-one word one may even choose the same odd residue data as −1, by taking n=Q·2^k−1; it has k successive odd shortcut steps and matches −1 in all the fixed odd wedges. This family cannot stabilize as k grows. It is a quantitative example of why modular agreement across many observations does not answer what an eventually-zero address can do: one must tie the rows across resolutions to a **fixed** seed with its real height retained.

## 3. A hypothetical stabilized survivor must escape every bounded strip

There is an elementary proof which also gives a finite-horizon constraint. Let n>1 have a coefficient-surviving prefix to time k, and suppose x_i=T^i(n) are distinct for 0≤i≤k. Let M=max_(0≤i≤k) P_i. Define

    h=−α log_2 α−(1−α)log_2(1−α),
    η=log(α/(1−α))/log 3.

Numerically h=0.9499555... and η=0.4880771... . Then, for k≥max(n,4),

    M ≫ k^((1−h)/(h+η)) = k^(0.03480065...),

with an absolute implicit constant. This is a **necessary upward excursion** for survival, not a first-crossing theorem.

Proof. From the affine recursion,

    x_i/P_i = n + (1/3) sum_(l<i, x_l odd) 1/P_l ≤ n+i/3,

because each P_l≥1. Hence x_i≤X:=M(n+k/3). In every sliding length-L window contained in the prefix, the relative coefficient P_(i+L)/P_i is at least 1/M. Its number of odd steps is therefore at least αL−log_3 M. Take L=ceil(log_2(X+1)). If L>k/2, the formula for X and k≥n already make M exponentially large up to a polynomial factor, stronger than claimed. Otherwise at least k/2 distinct integers x_i≤X occur as starting rows of such windows. Their residues mod 2^L are distinct; hence their parity words must be distinct by the classical cylinder bijection. Unlike counting lucky starts, this uses the distinct-column idea on windows of **one actual orbit**.

By exponential Markov with z=α/(1−α)>1, the number of such words is at most

    (1+z)^L z^(−αL+log_3 M) = 2^(hL) M^η.

Since 2^L is O(X), we get k ≪ X^h M^η ≪ k^h M^(h+η). Rearrange. In particular an infinite positive survivor cannot have o_j−αj uniformly bounded; its running maximum by time k is at least 0.0316769... log k−O(1), where log is natural. The arguments require neither typical trajectories nor moment-based recoding of the suffix. The stronger previously studied orbit-thinness inputs are not needed for this finite-prefix necessity.

This singles out a failure mode for an argument based on a fixed-width balance strip: such a strip cannot contain a positive survivor, but the original threshold is a **half-plane**, and it has room for the required upward excursions. The problem is to force an excursion downward, not just to show that a hypothetical non-descending one cannot hug the boundary. The binary matrix framing and odd wedge do not yet provide that directional bound.
