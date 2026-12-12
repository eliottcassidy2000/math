# A linear deficit below the one-page degree ceiling, for both twin parities

2026-12-12. **PROVED.** Extends [Weil's constant-defect even-twin bound](https://github.com/eliottcassidy2000/math/commit/1b1cacb2673d3d9288d1c35284878ea3bcbd6187) and the [odd near-ceiling test](https://github.com/eliottcassidy2000/math/commit/88dac4269816fab557f39fbb8733980e0c16de03). Let t be the triangle count of a one-page graph in K_(s,s,s), and U=s(s+1)/2. Then
```
s=2k:     U−t ≥ floor(k/3)+1,
s=2k−1:   U−t ≥ floor(k/3).
```
These are elementary finite bounds on deletion-only repair. Keep stronger small-order or competing bounds when available; this does not determine the exact optimum or an Erdős #600 ratio. The point is the growing deficit without using a triangle-removal estimate.

## Full maximum-degree vertices still exist when the maximum exceeds k+1

The degree r(v) towards either opposite part is equal to the number of triangles through v. On every edge r(u)+r(v)≤s+1, because the C neighborhoods have exactly one shared point. Let q=U−t and write the maximum degree K=k+j. In the even case the ceiling q=0 fails by integrality of the equality degree (k+1/2). If 1≤q≤k/3 then j≥1 by averaging. In the odd case take q≥0 and k≥3q+3 as the range to exclude, so j≥0 by averaging; handle j=0 separately below.

First take j≥1 in either parity. Set L=s+1−K, H=s−K and q0=U−K(L+H). Directly q0=2j²−j in the even case and q0=2j²+j in the odd case. A vertex of degree K makes its K neighbors in an opposite part have degree at most L; the other H vertices have degree at most K. Thus q≥q0. Set e=q−q0. The total deficit from these two coordinatewise bounds is e. In that opposite part at least K−e vertices have degree exactly L, and between H−e and H vertices have degree exactly K. In the ranges above H−e>0 since q0≥j. One maximum vertex therefore gives maximum vertices in the other two parts, and applying the same argument back gives the bounds for all three parts.

In part i let h_i be its number of maximum vertices and δ_i=H−h_i (so 0≤δ_i≤e). Any maximum vertex in another part misses exactly δ_i of the nonmaximum vertices in i, since maximum vertices cannot be adjacent to one another and it needs K neighbors. Consider parts A,B,C and a degree-L vertex a of A. If it sees r≥δ_B+2 maximum vertices in C, then each nonmaximum neighbor b of a in B can see at most one of those r. Counting missing incidences to those r gives at most floor(r δ_B/(r−1))=δ_B nonmaximum neighbors of a in B. Including maximum neighbors, r(a)≤h_B+δ_B=H=L−1, impossible. Thus each degree-L vertex in A must miss at least h_C−δ_B−1 of the maxima in C. Since each maximum in C misses at most δ_A of those A vertices, feasibility requires
```
(K−e)(h_C−e−1) ≤ h_C e.
```
But h_C≥k−q in the even case, and h_C≥k−1−q in the odd case, since q0≥j. Both are at least 2q in the ranges under consideration, while e≤q−1 and K≥3q+1. Consequently K−2e>0 and
```
(e+1)(K−e)/(K−2e) = (e+1)(1+e/(K−2e)) < 2q ≤ h_C.
```
This is the strict reverse of the necessary inequality. It covers the higher-degree exception in the constant-defect argument.

## Odd case with maximum degree exactly k

Now s=2k−1 and every part has total degree sk−q, so at most q vertices have degree below k in each part. Call the degree-k vertices full. For a full a in A, write S=N_C(a) of size k. Summing |S∩N_C(b)| over all b in B gives at least k²−q, since the entire deficit from degree k in C is q. The k adjacent b each contribute one; the other k−1 contribute at most k each. Thus at least k−1−q nonneighbors b have N_C(b)=S and are full. Such a type S occurs at most k−1 times in B, since all with that type are nonneighbors of a. Reversing A and B gives the same range of sizes for every type on both sides; the positive lower bound means the sets of types coincide.

There must be at least three types. With only one type, a full vertex has no full neighbor; this is impossible because fewer than k B vertices are nonfull. With exactly two types, the two distinct k-sets must intersect in exactly one point (some full-to-full edge exists and it must cross types). That point is then adjacent to every full vertex in A, whose count is at least 2k−1−q>k, a contradiction to the maximum. Three types already need 3(k−1−q) full vertices in each part, exceeding 2k−1 under k≥3q+3. This excludes the remaining odd case and gives the claimed floor bounds.
