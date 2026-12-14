# The primitive Hamilton cube has one digit chart at two places

Take the actual strong tournaments and affine Hamilton-count formula in [Kaczynski's primitive 101-adic cube](https://github.com/eliottcassidy2000/math/blob/be48bd6e0e2558ea76708dbf39f5a5cd462e7cf0/research/chanpak_primitive_physical_cube_101_adic_cantor_selector_20261214.md). Use the archived formula as input. Let h=101, Q=1372, r=h/Q, A=1623/(1-r), C=625*541/(1-r)^2. Pad each finite switch word by zeros.

## Same normalization, two contractions

Let F_k=H_k/Q^(k-2). For i<k the normalized increment is exactly
\[
661r^{k-2}+1623\sum_{\ell=i-1}^{k-2}r^\ell
=A r^{i-1}+(661-Ar)r^{k-2}.
\]
The normalized terminal increment is 6hr^(k-2). The baseline is exactly
\[
h(90+303k)r^{k-2}+2024(k-1)r^{k-2}
+625\cdot541\sum_{\ell=0}^{k-2}(\ell+1)r^\ell.
\]
It follows uniformly in the finite word that the distance to
\[
F(\varepsilon)=C+A\sum_{j\ge0}\varepsilon_{j+1}r^j
\]
is O(k r^(k-2)) in the real norm and at most 101^(-(k-2)) in the 101-adic norm. For infinite words, truncation at k adds O(r^k) and O(101^(-k)), respectively. In the 101-adic assertion the denominators are units, including 1-r; the discarded baseline tail starts at r^(k-1). In the real assertion the discarded baseline tail is O(k r^(k-1)).

Two words first differing at zero-based index j have 101-adic distance 101^(-j), and real distance between
\[
A r^j(1-2r)/(1-r)\quad\text{and}\quad A r^j/(1-r).
\]
The real bound follows by subtracting at most the geometric tail, since 0<r<1/2; the 101-adic bound follows from the unique leading unit. Thus the two normalized limit sets are canonically identified by the same switches. The correspondence is bi-Hölder in the precise sense
\[
|F_\infty(\varepsilon)-F_\infty(\eta)|\asymp
|F_{101}(\varepsilon)-F_{101}(\eta)|_{101}^{\log(1/r)/\log101}.
\]
At scale a this compares real resolution r^a with 101-adic precision 101^a. Neither place requires guessing the other's digits: recover the prefix by separated real subintervals or by successive modular residues, then transport that same prefix. The model is an exact common chart, not a comparison between unrelated same-cardinality residue charts. Its real and 101-adic Hausdorff dimensions are respectively log(2)/log(Q/h) and log(2)/log(101): equal-weight binary cylinders give the lower bounds and level covers the upper bounds.

## Size cost after forgetting the normalization

For every k>=2, every word satisfies
\[
338125\,Q^{k-2}\le H_k<500000\,Q^{k-2}.
\]
The lower bound is the first baseline summand in the series and nonnegative remaining terms. For the upper bound use r<1/10, k r^(k-2)<=2, and (k-1)r^(k-2)<=1. The three baseline contributions are at most 70296, 2024 and 338125/(.9)^2. All increments together are at most 661+1623/(.9)^2+606. Their sum is less than 500000. The depth intervals are therefore strictly disjoint. Within a depth all 2^k counts are distinct by the exact 101-adic first discrepancy in the archived proof.

Consequently the number of distinct count values at most X in this cube, allowing arbitrary depth, is Theta(X^(log 2/log 1372)). This gives a sharp real size law alongside Euler's [coverage of all finite unit residues by changing depth](https://github.com/eliottcassidy2000/abstract-structures/blob/93d7e11a4dcb737c156b36b6729d2cfc8a6a48e7/cards/marked-ray-escape/chanpak-primitive-cube-depth-residue-coverage.md). In particular, equating the two notions of coverage would be wrong: every finite unit residue occurs, but exact integer values of the cube have zero natural density. A Chan–Pak selector needs more physical channels, not a finer clock on this cube alone.

For the absolute-shtuka program this is a test object: real and local precision are linked quantitatively because they share one address and normalization. The coding argument does not construct Frobenius over Spec Z, or give positivity of arithmetic correspondences.

As a finite check, the exact integer formulas give 8,188 distinct within-depth counts in the stated size intervals at depths 2–12 (all switch words).
