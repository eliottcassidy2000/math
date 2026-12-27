# Ordinary paths and odd packings on the reflected binary selector

The reflected selector uses nested mirror pairs. Write D_t and L_t for the added vertices that dominate and lose to all earlier noncentral vertices, respectively. Work from the inside out, t=1,...,m. Even order has no center. Its flag b_t=1 means L_t→D_t; otherwise D_t→L_t. In odd order with fixed site c, the reflected flag instead concerns the contact L_t→c→D_t, and does not read the arc within the pair. These are **different physical registers**.

## Even order: an all-rung recurrence and mod-16 restriction

For an inner board A, let P=Σ_{S⊆A} H(A[S]) x_S over commuting square-zero variables, with H(empty)=1. A flagged wrapper either uses its two new vertices as endpoints (old H) or uses the domino L_t→D_t, with the remaining vertices split into two ordered paths, empty allowed. Correct the empty inner subset, where only the domino itself is possible. Thus
```
P_new = (1+x)(1+y)P + b_t xy(P²−1).
```
This extends the peer's exact one-step two-path split to every ordered number of paths. Put K_t(j)=[x_all]P_t^j. Then
```
K_0(j)=1,
K_t(j)=j² K_(t−1)(j)+b_t j [K_(t−1)(j+1)−K_(t−1)(j−1)],
H=K_m(1).
```
For j=0 interpret the RHS as zero at t≥1. All K_t are even integer polynomials, monic of degree 2t. For t≥1 they have zero constant term, so K_t(2) is divisible by 4. For t≥2 the recurrence at 2 gives 16|K_t(2): 4K_(t−1)(2) is divisible by 16 and K_(t−1)(3)−K_(t−1)(1) is divisible by 8 because 3²−1=8. Therefore for every m≥2,
```
H ≡ 1+4b_2 (mod 16).
```
This improves the modulo-four restriction specifically on these even selector boards. A single flag at rung t≥2 gives H=1+4^(t−1); two flags at rungs 2 and 3 give H=37 rather than 21. Direct labeled Hamilton DP checked all 127 effective flag words for 1≤m≤7.

## Odd order: the physical center matters

If the odd board is nested about c with D_t→c→L_t at every pair, its reflected count is **exactly one**, regardless of the internal arcs. For the outermost pair a reflected Hamilton order either starts at D_m and ends at L_m, or must use L_m→D_m consecutively. The latter would require two consecutive reflected positions, which is impossible on odd order. Induct on the remaining board. Thus a recurrence valid for odd nested wrappers does not by itself track the odd all-odd reflected selector.

For the actual odd selector choose all pair-internal arcs D_t→L_t, which do not affect the reflected count. Then deleting c leaves the transitive order D_m,...,D_1,L_1,...,L_m. Write w_i=1 iff c points to the i-th vertex in that transitive order, so w is anti-palindromic. The ordinary count is the exact two-cut sum
```
H = w_1 + (1−w_(2m))
    + Σ_(w_a=0, w_b=1, b≤a+1) 2^max(0,a−b−1).
```
The path before c is increasing in the transitive order, ending at a, and the path after c is increasing, starting at b. The endpoints force every index outside (b,a); inside that interval every index is free. If b=a+1 there is a unique split; if b>a+1 no split covers the intervening vertices. The first two terms are the two empty-side cases. In particular m=2 and w=1100 gives **ordinary H=11 and reflected H_J=3**. This explicit five-site board (two pairs both pointing from D to L) shows that the odd nested-wrapper divisibility-by-three result does not extend to the actual odd reflected selector.

## Every named disjoint odd-cycle packing in the even wrapper

Let Q_A(z)=Σ_packing z^(number of cycles) x_(union of cycle vertices), counting directed simple odd cycles up to changing their starting point. If the outer pair is unflagged, no cycle uses it. If flagged, any cycle touching it must use both sites and is D_t→(a directed path on a nonempty inner subset)→L_t→D_t. It is odd exactly when that subset has odd size. Thus the exact update is
```
Q_new(z)=Q_A(z) [1+b_t z xy P_A^odd].
```
The square-zero rules enforce named disjointness with the preexisting packing. This gives a compact factorization for this nested carrier, not a complete packing invariant on arbitrary simultaneous tournament pairs. Nor does any of these restrictions settle full Chan–Pak.

## The mod-eight question for every even self-converse board

Under reversal of a cycle followed by applying J, all directed odd simple cycles form two-element orbits (their odd supports cannot be invariant). The positive odd-cycle packing identity gives H≡1+2c+4d (mod 8), with c the number of odd cycles and d the number of unordered disjoint odd-cycle pairs. An invariant disjoint pair must be {C,JC}, so d modulo two is exactly the number of disjoint-mate orbits modulo two. Consequently

    H ≡ 1 + 4 · #(odd-cycle reversal orbits whose cycles contain a full mirror pair)  (mod 8).

The reason is cancellation: each disjoint-mate orbit contributes once through 2c and once through 4d, and contributes zero mod 8 in total. A remaining orbit has C meeting JC iff its cycle contains both vertices of at least one mirror pair. This statement is not restricted to the nested selector.
