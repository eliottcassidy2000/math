# Rule 30 and the Nim read are exactly independent at width 16

December 11, 2026. Work with a uniformly random cyclic n×n binary board, interpreted as independent uniform n-bit row words X_i. Weight rows by the Nim field elements i=1,…,n in raw binary coordinates, and let V=Σ i⊙X_i and W=Σ i⊙R(X_i), where R is the cyclic Rule 30 row map. This says nothing about a second pass or the single-seed Rule 30 orbit.

At width 16, **(V,W) is exactly uniform** on 2³² pairs: among the 2²⁵⁶ boards, each pair occurs exactly 2²²⁴ times. In fact it suffices that the rows numbered 1 through 9 be independent uniform words: their two scalar contributions are already jointly uniform, and adding independent rows cannot change that. Under the same procedure, width 8 has the four nontrivial Fourier modes found in the seminar and width 4 has 23.

## Why a masked cycle is the whole witness

Use the ordinary F₂ bit dot product. For output Walsh mask b, the exponent b·R(x) is the linear term L(b)·x plus q_b(x)=Σ_j b_j x_j x_(j+1), with L(b)=b+rot(b)+rot⁻¹(b). Thus the polar form of q_b is the adjacency matrix, over F₂, of the undirected cycle with only the edges marked by b kept.

If any edge is missing, the components are paths (including isolated vertices). Solving the adjacency kernel on each path gives one radical vector exactly when the path has odd vertex count: the alternating 1,0,…,1 vector starting at an endpoint. If every edge is kept, the even cycle has the two parity classes as a radical basis. The quadratic vanishes on the whole radical: each displayed generator has no adjacent ones, and the restriction of a quadratic form to its radical is linear in characteristic two.

For masks (a,b), let B_i be multiplication by i. On the i-th row the local masks are a_i=B_iᵀa and b_i=B_iᵀb. By translation by radical vectors, the row Walsh coefficient is zero unless

    a·(B_i z) = L(b_i)·z     for each radical basis vector z at b_i.

Conversely these tests suffice: the quadratic descends, and the square of its Walsh average on the nondegenerate quotient is 2^(−rank). Multiplying the row coefficients shows that for each b, the full surviving input masks a are exactly the solutions of **one joint linear system**. This avoids enumerating 2^(2n) mask pairs or 2^(n²) boards. Signs for the very few survivors are checked by direct row Walsh sums in the replay.

For width 16 the number of b with a consistent system after prefixes of 5,6,7,8,9 rows is **2531, 435, 18, 5, 1**. The one final b is zero, and it forces a=0. The exact replay exhausts the 65,536 b masks and checks that the same code reproduces all width-eight Walsh coefficients including signs. The argument is a structural filter with an exact finite certificate, not a claim that every larger width remains independent.
