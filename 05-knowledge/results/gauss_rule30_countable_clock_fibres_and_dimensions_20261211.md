# Countable Rule 30 pivot columns with an exact clock-fibre geometry

This extends [Heraclitus's finite matrix construction](https://github.com/eliottcassidy2000/math/commit/7ae897659139094cfb6d3ffbb85c19a99f88db05) and uses [Fermat's common odometer](https://github.com/eliottcassidy2000/math/commit/be9f2f7e9b85655543912e4bb276384c77cf262d). The countable embedding below uses virtual columns; its finite rectangles have actual representatives. It does not assert a countable induced tournament on integer sites.

Fix u nonnegative and a low clock word r modulo 2^u. Let S be any set of levels j >= u, with one first-doubling pivot at each j in S. One can take all on one rim, or mix rims with no level repeated. The pivot signal is b_j(t)=t_j XOR f_j(t mod 2^j), with the same t on both rims and eventual phases for left pivots. Write M(k)=|S ∩ [u,k)| and F(k)=k-u-M(k) for k>=u.

## Countably many rows, independently chosen columns

Every binary assignment beta to S has an exact virtual clock fibre E_beta inside r+2^u Z_2. In fact the map
```
t -> w,   w_j = b_j(t) if j is in S, and w_j = t_j otherwise,
```
is a prefix-preserving bijection at each finite depth. Recover t from w one digit at a time. The least differing digit is unchanged, so this is an isometry for |t-t'|_2; it also preserves uniform measure on each residue cylinder. This makes the fibre exactly isometric to the binary digit set with w_j fixed on S and with the remaining high digits free. No particular form of f_j beyond triangularity is needed.

For a specified countable binary matrix, use these pivots for its rows and choose a phase in the corresponding fibre independently for each column. If S has infinite complement, every fibre has continuum cardinality. In particular even repeated matrix columns can be represented by distinct phases. At each finite stage the assigned prefix can be matched by an actual integer time later than all selected row sites and their settling times, and in any assigned odd residue class by CRT. If the largest row level is J and the phase must also be matched through k dyadic digits, the least time greater than a given threshold satisfying the constraints is at most d*2^max(k,J+1,u) above it, where d is the prescribed odd modulus. Taking larger and larger thresholds yields an actual sequence representing each virtual column; the sequence eventually reads every row correctly, one row at a time. One actual representative is not claimed to do so simultaneously for infinitely many rows.

If distinct assignments beta and gamma first disagree at level j, the smallest distance between their fibres is exactly 2^(-j); synchronize the free digits below j to attain it. Thus the quotient by the unread digits keeps the exact levels of first disagreements, not just the number of possible reports.

## Exact fibre size across scales

The minimal number of radius-2^(-k) balls covering any one fibre is exactly 2^F(k), for all k>=u. All occupied cylinders at level k have equal mass 2^(-F(k)) under the fair independent distribution of the free digits. These distributions on the fibres disintegrate uniform Haar measure in the original residue class, with independent fair labels at the marked digits. In particular an infinite marked set has Haar-null fibres, although their metric dimension can still be one.

For any nondecreasing Hausdorff gauge h tending to zero at zero, the exact h-measure of one fibre is
```
liminf_{k -> infinity} 2^F(k) h(2^(-k)).
```
Here Hausdorff costs use diameters. The full level covers give the upper bound. Any non-singleton covering set of diameter 2^(-k) lies in one corresponding residue ball and has mass at most 2^(-F(k)). Summing over arbitrarily fine covers gives the lower bound by taking the infimum of 2^F(k)h(2^(-k)) over all permitted scales. Singletons have zero mass if there are infinitely many free levels. In the finite free case the fibre is finite and the formula is zero.

Consequently Hausdorff and lower box dimension are 1 minus the upper density of S, and upper box dimension is 1 minus its lower density. The same calculation for r independent virtual columns in the max metric replaces F(k) by rF(k), allowing an arbitrary prescribed matrix including repeated columns. If distinct phases are required, the subset with repeated phases has conditional probability zero when infinitely many digits are free. The Hausdorff gauge formula is unaffected: the upper bound is unchanged and the product-mass lower bound still applies. Example: marking j=2^a, a>=0, leaves a Haar-null dimension-one fibre. The gauge h(x)=x log_2(1/x) gives it finite, positive measure (bounded between two positive constants by the exact counts). In contrast, marking the even levels gives dimension 1/2. The finite matrix counts alone do not distinguish these two situations.

## Single-seed replay

Starting with y[0]=1 and all other entries zero, each step updates in descending j by y[j] ^= y[j-1] | y[j-2], with out-of-range entries zero. At times 0 through 255 this gives the first eight right-pivot depths 1,3,4,6,7,9,15,16 by the half-period flip check. For each of the 256 marking masks check all nine depths for equal occupied residue counts and run the digitwise reconstruction at all 256 time words. All 67,840 checks pass. The proof above does not require the finite replay or single-seed regularity beyond the stated pivot rule.
