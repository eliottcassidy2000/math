# Sparse unrestricted tomography by anchored four-flats

Let q=2^n, n>=4. A physical binary seam is the edge mask B(x,y)=1+ (f(x)+f(y))(x+y) over F2, for arbitrary marked covectors f(x) on F2^n. A probe returns one trit, the ordinary sum of a mask's six edges on a four-point affine plane, reduced modulo 3.

**Theorem.** The worst-case nonadaptive trit query complexity for every physical seam mask is Theta(q log q). Explicit bounds are

    ceil((n q - n(n+1)/2)/log_2(3))
        <= queries <= ceil(n/3) [14 + 126(q/8 - 1)].

This uses the sharp unrestricted sixteen-row decoder proved in [the preceding note](additive_seam_four_point_mod3_unrestricted_binary_inverse_20261213.md). No optimal-flat, sparsity, or shared-edit promise is used. The earlier method queried all q(q-1)(q-2)/24 planes.

## 1. The anchor edges suffice

Work with b=1+B (the complemented bit). Fix an ordinary basis e_1,...,e_n. Read all edges incident to {0,e_1,...,e_n}. There is a unique gauge with f(0)=0 and f(e_i)(e_j)=0 for i<j: subtract a common covector and then add a uniquely determined alternating linear map. These changes preserve b.

The anchor edges determine the entire gauge, with all sums now binary:

    f(e_i)(e_i) = b(0,e_i).
    f(e_i)(e_j) = b(e_i,e_j) + b(0,e_i) + b(0,e_j),  j<i.
    f(x)(e_i) = b(x,e_i) + b(0,x) + f(e_i)(x) + b(0,e_i),

where the last line is only needed for x outside the anchor set. Hence every edge follows. In particular, the gauge map to seam masks is injective: a zero change on the anchor edges forces every normalized covector change to vanish. There are exactly 2^(n q - n - binom(n,2)) masks, proving the trit decision-tree lower bound even adaptively.

## 2. The fixed interpolation charts

Put the n basis vectors in ceil(n/3) groups of size at most three. Extend each group to a three-dimensional subspace S; pick a fixed point x_C in each nonzero coset C of S. Read all planes on S+<x_C>. This is a four-flat containing S and the entire chosen coset. Every needed anchor edge is in one such chart: the anchor is in S and its other endpoint is either in S or in the chosen coset.

The sixteen-row theorem reconstructs each full chart mask from its 140 trits. Each family has q/8-1 charts. Distinct charts of a family intersect in S, so its 14 plane trits are paid only once; each chart adds 126. Any further overlap across groups only saves probes. The choices are fixed before seeing the data.

## 3. A small local decoder, not a board census

For a chart first solve its fixed ternary incidence system for any edge-vector W with the given trits. The kernel is exactly the vertex potentials u_x+u_y (preceding note). Choose u_0 and then each u_e on an affine basis: for each basis edge from 0 there are only two choices giving W_0e+u_0+u_e in {0,1}. At most 3*2^4=48 seeds survive.

Propagate the potentials through planes with three vertices already known. There is at most one value at the fourth vertex making all three incident entries binary and the total even: if two worked, all three incident bits would flip, contradicting even parity. Every remaining vertex is reached, e.g. x=e_i+(x+e_i) using 0 and choosing a set bit of x. Finally check physicality by the binary anchor equations in section 1. Existence is promised, and the sixteen-row theorem gives uniqueness.

The same geometry gives two independent reasons for the scale q log q: the physical gauge has about n bits per row, and each constant-size local chart recovers missing mixed comparisons without any global search.
