# Odd-order addresses of a normalized cubic: an exact transposition census

Use the [normalized cubic packet](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e1c8a79acf50b98f35683f895a881c0473dcaf90/sources/fermat-odd-board-witt-carry-cubic-orbit-quotient.md): the three entries of a nondegenerate sum-zero triple, after the scale e₂/e₃, are roots of T³+JT−J with J=e₂³/e₃². Its six addresses are the ratios of ordered distinct roots. Here an address is *odd* if it lies on some odd return board, equivalently if its multiplicative order is odd. The question is independent of whether the associated carry happens to vanish at a particular digit.

## Exact count for transposition Frobenius

Let p≥5 be prime and let m be the odd part of p+1. Among the **generic transposition orbits** (one rational root and two conjugates, with e₂e₃≠0 and distinct roots), the number that have at least one odd address is exactly
```
(m−1)/2 − [3 divides m].
```
Each has either two or six odd addresses. More precisely the pairs of parameters below decide which.

Scale the rational root to 1 and write the conjugates as t,t^p, where t+t^p=−1 and t is not in F_p. Their ratio u=t/t^p has norm one, u≠1,−1, and t=−u/(1+u). This is a bijection from the admissible u to the trace−1 conjugate entries: if u has norm one then t^p=−1/(1+u). Swapping the two conjugates replaces u by u⁻¹ and makes no other identification, since the rational member of the triple is unique.

If u is not odd then neither t nor t^p can be odd, since otherwise both would be odd and their ratio would be odd. Hence there are no odd addresses. If u is odd, u and u⁻¹ give two addresses. Let η be the unique square root of u in the odd subgroup of the norm-one group, and set s=η+η⁻¹ in F_p. Then
```
t = −η/s.
```
The denominator is nonzero since η is odd. The other four addresses are odd exactly when −1/s lies in the odd subgroup of F_p*. Thus two versus six is an ordinary scalar condition, without extension-field Witt arithmetic. To count admissible orbits, pair the m−1 nonidentity odd u by inversion, then exclude the single inverse pair of order three if it exists. That last pair is exactly the triangular locus e₂=0. Nontrivial generic transposition orbits cannot give exactly four odd addresses.

## Fermat-prime consequence

If p−1 is a power of two, the odd rational subgroup is {1}. No generic split cubic has an odd address (all ratios are rational and none is 1). No generic transposition orbit has six odd addresses either: −1/s=1 requires s=−1 and then η is triangular. Every eligible transposition orbit therefore has exactly two. At a Fermat prime p≥5 their exact count is (p−5)/4. At p=17 the eligible transposition parameters are J=9,12,13, and each contributes two sites; the irreducible J=10 from the earlier carry computation is in a different class and gives six. In any irreducible cubic, each ratio has norm one from F_(p³), hence order divides the odd integer p²+p+1, giving six odd addresses.

A direct F_(p²) replay checked 456 generic transposition orbits for primes 5≤p≤89: enumerate trace−1 entries, form J, discard duplicate J and the triangular locus, and test each ratio by the odd part of p²−1. These are statements about the normalized read on the odd-board slice, not a common source pivot or a distribution of its higher carries.
