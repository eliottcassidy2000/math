# Exact joint image/kernel loss at every DVR precision

The [original w180512](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M50779.lean#L285-L315) becomes [red_image_kernel_dist_le](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/8e2ccc599a3c57fd94fcc6dfe50b3b353cc9c50a/Edition/P/Auxiliary/L/LocalMapDefectsAndReduction.lean#L291-L321). The current edition main revises its source-check workflow, not this definition. The source first takes image containment and a measured defect bound from w738573 / red_shift_bounds, then transfers the same bound to the kernel using rank-nullity and rank preservation under reduction. The map-plus-kernel distance contraction and two triangle inequalities give the factor two. That is a measured residue-field statement, not a Smith theorem inside Lean.

## Exact ordinary finite-module comparison

Let O be a DVR, p its uniformizer, S a saturated submodule of a free source lattice, and t an integral linear map to a free target lattice. Work modulo p^h, h>=1. Write U for reduced S, I for the reduction of the saturated generic image in the target, and K for the reduction of the saturated generic kernel in S. In the finite modules use lowercase f for the reduced map and put N=ker f (in the full source), I0=f(U), K0=U intersect N. Distances are d(A,B)=len A+len B−2 len(A intersect B), where len is O-length. If the nonzero Smith factors of t restricted to S have exponents a_i, let E_h=sum_i min(h,a_i). Then I0⊂I and K⊂K0, with both lengths of the respective quotients **equal to E_h** by Smith normal form. Generic zero factors do not cost anything.

For any finite-module submodule X in the source, put Y=f(X), L=X intersect N. Define the nonnegative integers
```
A = len(I0 intersect Y) - len f(U intersect X)
B = len(I intersect Y) - len(I0 intersect Y)
C = E_h - (len(K0 intersect L) - len(K intersect L)).
```
Then the exact identity is
```
 d(I,Y) + d(K,L) = d(U,X) + 2E_h - 2(A+B+C).
```

**Proof.** Rank-nullity with lengths shows that d(I0,Y)+d(K0,L)=d(U,X)-2A. Enlarging I0 adds E_h but removes 2B from that distance. Shrinking K0 subtracts E_h but adds twice the length of the disappearing intersection with L. This length is E_h−C; it is at most E_h because its quotient injects into K0/K. These are all the corrections. The upper bound is attained by X=U. More generally equality is equivalent to three separate tests: every common reduced image lifts from U intersect X; the extra saturated image creates no new intersection with Y; and K0 intersect L surjects onto K0/K.

Thus the sharp overcharge is 2E_h at each h. Its first differences divided by two count Smith exponents at least h. For exponents (0,2,5), the sharp charges at h=1..5 are 4,8,10,12,14. Mod p sees only how many positive exponents there are; higher jets tell those exponents apart, without reading which frames or Frobenius action produced them.

Direct replay checked the identity and the signs of all three corrections in 4,104 cases over Z/2^h for h=1..3, with diagonal maps, full or coordinate-line source, and every two-generator comparison submodule. This is an ordinary DVR model and a pinned reading audit; it does not claim a new Lean proof or a reconstruction of absolute shtukas.
