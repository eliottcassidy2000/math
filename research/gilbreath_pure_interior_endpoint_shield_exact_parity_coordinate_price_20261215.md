# Pure interiors reduce to one XOR, or vanish at dyadic span

This extends [Euclid's three-pulse separated companion rule](https://github.com/eliottcassidy2000/abstract-structures/blob/57db6dc4c919088d5c366d88d723b58dbe41d01a/abstract-concepts/gilbreath-even-separated-pulses-marked-companion.md) to arbitrary binary pulse interiors. The heights and reads below are for a supplied model, not a claim that arbitrary prime interiors have this form.

[Fermat independently obtained the general two-boundary clock and clarified the odd-spacing case](https://github.com/eliottcassidy2000/math/blob/62da31dafd615c5702e562d2158dd6e65ad6e565/research/gilbreath-three-pulse-two-endpoint-clock-rule90.md). The additional results below are the exact XOR support/read price, the dyadic shield for arbitrary interiors, and the coordinate obstruction.

Take a length-n+1 seed with endpoints w,v and interior h b_i (1≤i≤n−1, b_i∈{0,1}, h>0). Let L,R count the ones along the two exposed diagonals of the binary absolute-difference triangle of the interior string alone. Every interior comparison is exactly XOR times h. Until the last fold, the two endpoint paths never meet. On each step the endpoint is unchanged if its adjacent interior cell is zero, and otherwise pays one application of F_h(x)=|x−h|. Thus the exact apex is

    |F_h^L(w) − F_h^R(v)|.

This also gives an O(n log n) algorithm for arbitrary nonnegative endpoints using one Pascal transform at each side to get the two diagonal counts; after their quotient parts are exhausted the repeated reflections only need the parity of the remaining count. In detail x=q h+r, 0≤r<h; if k<q then F_h^k(x)=x−kh, otherwise the answer is r or h−r according to k−q mod 2. For a single interior pulse at distance A from the left and B from the right, the counts are the numbers of submasks conditions (A−1)⊆s or (B−1)⊆s, respectively, among 0≤s≤A+B−2. This recovers Euclid's even case and covers every odd spacing as well. For example with A=2, total distance 27 or 127, w=2,h=8, the first count is odd and the second is 2, giving cap one precisely for v in [5,7], [9,11], or [21,23].

## Capped endpoints: one bit, exact support, and dyadic shield

Now take 0≤w,v≤h. Two equal reflection phases give apex |w−v|; opposite phases give |h−w−v|. Their relative phase is the single XOR

    XOR over interior i of b_i · (binom(n−1,i)+binom(n−1,n−i)) mod 2.

For the left count parity, sum its Pascal endpoint weights over rows and use the hockey-stick identity ∑_(s≥i−1) binom(s,i−1)=binom(n−1,i); the right side is the reflected version. If either endpoint equals h/2, the two apex values coincide; no pulse reads are needed. Otherwise one XOR is necessary and sufficient when the coefficient row is nonzero.

Write m=n−1, let p be its popcount and r the number of trailing ones of m. The **exact** number of coordinates in this XOR is 2^(p−r+1)−2. Indeed U, the submasks of m, is a union of 2^(p−r) runs of size 2^r, separated by gaps. Its mirror is m−U=U. Thus the two combination masks are U without 0 and (U+1) without m+1; the symmetric difference is the two endpoints per run, minus the exterior two. In the nondegenerate endpoint case, every supported coordinate is necessary even adaptively if a read reveals only one b_i: otherwise flipping an unread relevant bit toggles the apex. This yields a sharp one-XOR versus almost full-coordinate contrast at m=2^j−2, when every interior b_i matters.

The coefficient row vanishes exactly when m is all ones in binary, equivalently when the endpoints are **a power of two apart**. Hence on every supplied dyadic cone with arbitrary pure {0,h} interior and both endpoints in [0,h], its apex is exactly |w−v| and the entire binary interior is immaterial. As a layer operation, with marked positions spaced by a power of two and pure sites strictly between them, the aligned folded outputs are exact neighboring differences of the marked heights. This asserts nothing about the nonaligned outputs or an automatic second coarsening.

[Replay](../04-computation/gilbreath_pure_interior_endpoint_shield_20261215.js) checks 167,608 cones, both endpoint phases, and the exact XOR support; no probabilistic assumptions enter.
