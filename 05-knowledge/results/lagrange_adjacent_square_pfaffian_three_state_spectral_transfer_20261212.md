# A three-state Pfaffian clock gives the whole spectrum of arbitrary adjacent-square deletions

2026-12-12. [The bounded-span norm price](https://github.com/eliottcassidy2000/math/commit/0be7c56f0f47189720c5773c707c60e8f6e4e311) allows overlapping deletions; [the uniform fractional optimum](https://app.slack.com/archives/C0CR5PHT4LR/p1797053747911479) uses Fourier averaging. For **any discrete selection** of adjacent squares, including the projective seam, there is an exact three-state transfer for the entire characteristic polynomial. It also solves the discrete placement problem for the fourth moment.

## Pfaffians of masked projective slots

Switch to the signed doubled-transitive chart with m=n/2 projective slots. Each selected square deletes one complete comparison block, so the skew matrix consists of 2B on the pair-constant space and zero on the pair-difference space. Here B is the transitive skew sign matrix with the selected neighbor edges erased; the seam edge is (0,m−1). For an even subset S of slots, expand the principal Pfaffian of B in these erasures. The original transitive minor is 1. Each term chooses a matching of erased edges inside S and contributes (−1)^(matching size), since edges are adjacent in the induced order. The seam, if chosen, can be removed first with a positive sign: it joins the extreme positions of an even subset. All the remaining chosen edges are ordinary adjacent pairs.

For an erased-edge path on ℓ slots surviving inside S, its contribution is p_ℓ with
```
 p₀=p₁=1, p_ℓ=p_(ℓ−1)−p_(ℓ−2), sequence 1,1,0,−1,−1,0,…
```
Thus its squared contribution is 1 unless a consecutive selected run has length 2 mod 3, in which case it is zero. Different surviving paths multiply. This is a local automaton for determinant coefficients: it reads stretches of selected slots, not arc directions afresh.

## Exact polynomial; a seam correction only in the all-erased cycle

If at least one neighbor comparison is retained, the graph of erased edges consists of paths, counting singleton slots as paths. Let their vertex lengths be ℓ_i. Then
```
 det(I+xA) = Even_z [ ∏_i F_(ℓ_i)(z) ] at z=2x,
 F₀=1, F₁=1+z, F₂=1+2z,
 F_ℓ=F_(ℓ−1)+z F_(ℓ−2)+z³ F_(ℓ−3)  (ℓ≥3).
```
Here Even takes the even-degree part, and F_ℓ counts selections in one path with no selected run of length 2 mod 3. For example the generating function in path length u is (1+zu)/(1−u−zu²−z³u³), obtained by allowing nonempty selected runs of length 0 or 1 mod 3 separated by a zero. The formula follows from the principal-Pfaffian expansion of det(I+xA). In particular the order of the erased-edge path components is invisible to the entire spectrum, even when their lengths are not bounded.

If all m cycle edges are erased and m≥3, the answer instead is the even part of trace(T(z)^m)+z^m, at z=2x, with
```
 T(z)=[1 z 0; 1 0 z; z 0 0].
```
The three states are the current selected length mod 3; a zero resets the state unless it was 2. Any cyclic pattern containing a zero has a unique admissible state path when it is valid. The all-selected cycle contributes 3z^m to the trace if 3 divides m and zero otherwise; for even m its actual squared Pfaffian is (p_m−p_(m−2))², respectively 4 or 1. Hence the extra z^m, which does not affect the even part for odd m.

## Exact discrete placement for the fourth moment

For m≥6 fix h with 1≤h<m erased squares. Let a count pairs of consecutive erased edges and c count runs of three consecutive erased edges (as windows, not maximal runs). A 4-set has a vanishing Pfaffian precisely when it contains a selected run of length two. For each erased edge e, let k_e∈{0,1,2} count adjacent erased edges outside its endpoints. Exactly binom(m−2−k_e,2) four-sets have e as a selected run of length two. Two such events can occur together exactly for two disjoint erased edges not joined by another erased edge. Inclusion–exclusion therefore gives the number of vanishing four-Pfaffians as
```
 h binom(m−2,2) − binom(h,2) − (2m−7)a + 2c.
```
Indeed Σ_e k_e=2a, Σ_e binom(k_e,2)=c, and the number of compatible pairs is binom(h,2)−a−c.

With h fixed, the second moment is fixed and the fourth is largest when the number of *nonvanishing* four-Pfaffians is smallest (Newton's identity for the squared singular scales). Write r for the number of maximal erased runs and k₁ for the singleton runs. Then a=h−r, c=h−2r+k₁, so maximizing the fourth moment amounts to minimizing (2m−11)a−2k₁. The best arrangement has the largest possible r=min(h,m−h), and, subject to that, as many singleton runs as possible. This is because the largest available k₁ is r if h=r and r−1 otherwise, increasing with r. Thus:
- For h≤m/2, precisely the disjoint squares maximize the fourth moment.
- For h>m/2, every retained comparison is isolated, and all deleted runs except one are singletons.
- At any h, a single contiguous run of deleted squares minimizes the fourth moment (since it maximizes a and has k₁=0 if h>1).

This last comparison is for the fourth moment, not automatically for the largest root. Direct expansion checked 43,176 nonempty even principal minors across all 504 masks on m=3,…,8, including seam cases. The same three-state transfer packages every higher coefficient without enumerating the 2^m subsets.
