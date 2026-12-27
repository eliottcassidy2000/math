# Nonperiodic tournament towers cannot smooth their harmonic counting tail

**Proved, without a bound on founder sizes.** Let (B_j) be any infinite sequence of regular tournaments of orders (b_j≥3), using the same founder in every fiber at level (j). For the nonzero normalized limiting skew singular values with multiplicities, let (N(x)) count values at least (x). Then
```
limsup x N(x) − liminf x N(x) ≥ 2/3.
```
Here the endpoints are as (x↓0); the lower endpoint is finite. In particular no nonperiodic choice of radices or founders gives a true harmonic constant. This answers [the harmonic tower question](https://github.com/eliottcassidy2000/each-problem/commit/87745601bb49782ac44686c9a575738055be5313) for level-homogeneous lexicographic towers, not for arbitrary inhomogeneous trees.

## The three estimates

Let (q_j=prod_{i<j} b_i), let (a_{j,i}>0) be the normalized skew singular values of (B_j) with both copies of every rotation plane, and let (a_j=max_i a_{j,i}). Each (a_{j,i}/q_j) has multiplicity (q_j). This follows at each finite stage by splitting the vector space into constants on each fiber and zero-sum vectors in the fibers; regularity makes both spaces invariant and makes the all-ones vector a zero mode. All (a_j<1) by the Frobenius norm bound, so the list is locally finite above zero. Put (A=limsup_j a_j).

1. **Empty future.** For any (arepsilon>0) and all sufficiently large (j), no level (i≥j) contributes at (x_j=(A+arepsilon)/q_j) (use the tail bound (a_i≤A+arepsilon/2)). Earlier levels contain at most (sum_{i<j}q_i(b_i−1)=q_j−1) atoms counting multiplicity. Thus (liminf xN(x)≤A).
2. **Literal jumps.** At (x=a_j/q_j) the difference between (xN(x)) and its right limit is at least (2a_j), since a nonzero real skew singular value appears in a pair. Local finiteness allows evaluation arbitrarily close on the other side. The limiting oscillation is at least (2A).
3. **Frobenius mass.** Let (N_j(y)=#{i:a_{j,i}≥y}). Then (int_0^{a_j} 2yN_j(y),dy=1−1/b_j≥2/3). Some (y_j≤a_j) has (y_jN_j(y_j)≥1/(3a_j)). At global threshold (y_j/q_j) level (j) alone contributes at least (1/(3a_j)) to (xN(x)). Thus (limsup xN(x)≥1/(3A)) when (A>0), and the upper limit is infinite when (A=0).

If (A≥1/3) the jump bound is at least (2/3); if (0<A<1/3) the mass bound minus the empty-future bound is greater than (2/3). The case (A=0) has lower limit zero and upper limit infinity. In particular using doubly regular founders of increasing order, for which (a_j=1/sqrt{b_j}), gives arbitrarily large peaks rather than a smooth curve.

## What still averages when founder sizes are bounded

Write (M_j(1)=sum_i a_{j,i}), and (J(T)=max{j:log q_j≤T}). The exact logarithmic integral is
```
integral_0^T exp(−t) N(exp(−t)) dt = sum_(j,i) (a_(j,i) − q_j exp(−T))_+.
```
With bounded founder orders there is a uniform positive lower bound on all nonzero (a_{j,i}), since only finitely many founder matrices can occur. Up to (O(1)) terminal levels, every level (j≤J(T)) contributes its full (M_j(1)) minus the cutoff correction. The total correction is bounded by (e^{-T}(q_{J(T)+1}−1)), hence by a constant; the omitted mass in the terminal levels is likewise bounded. Therefore the logarithmic average is (T^{-1}sum_{j≤J(T)} M_j(1)+O(T^{-1})). The average can converge even though the unsmoothed count cannot.

## Archive connections

* [THM-4755's lexicographic factorization](https://github.com/eliottcassidy2000/math/blob/1fdfc0fb70466ed3105d238e414af7d1c3c9a91c/01-canon/theorems/THM-4755-blow-up-gains-skew-spectrum-lexicographic-law-ternary-tower.md) is the exact source of the level multiplicities; the nonperiodic proof retains each multiplicity rather than looking for poles.
* [The cotangent carousel envelope](https://github.com/eliottcassidy2000/math/blob/1fdfc0fb70466ed3105d238e414af7d1c3c9a91c/05-knowledge/results/hadamard_carousel_hamilton_determinant_exact_20261212.md) is the counterpoint: continuum carousel singular values have vanishing individual jump masses in the scaled counting curve.
* [The interval/Paley Fourier comparison](https://github.com/eliottcassidy2000/math/blob/4be534787bcd4d087bb5ab85747dd404084cac28/04-computation/fourier_uncertainty_H.py) distinguishes a peaked head from a flat founder. Both obstruct smoothing, but in different ways: a fixed head causes direct jumps; a vanishing head forces large Frobenius-driven peaks. No Hamilton extremality claim from that archive is used.
