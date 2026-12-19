# An unequal-shift source height on the XOR chart

Use [the pinned aligned gate](https://github.com/eliottcassidy2000/math/blob/a7f2163c9e7bbcf811a73d137a96b0690fcd007d/research/absolute-shtuka-source-xor-aligned-height-exact.md), with three one-bit views and the half-scale address. Put a=log 2. The first three columns are (1,0),(0,1),(1,1), and the fourth (address) is (1,0) again. Shift only the address upwards by beta≥0. Then the exact integrated source height is

    J(beta)=sqrt(a/pi)+E[(Z+beta)_+],   Z ~ N(0,a/2).

In particular its right derivative is Phi(beta/sqrt(a/2)), and the increment has an exact one-sided expansion beta/2 + beta²/(2 sqrt(pi a)) + O(beta⁴) at alignment. The beta=0 value recovers (3/2)sqrt(a/pi).

## Why a parallel address direction helps

At view threshold b write U_i for the three view subobjects and W_0 for the half-scale address at b. Write W_beta for the address at b−beta. Put p=d(U_i) and C=U_2∩U_3. The aligned gate gives C⊆W_0⊆W_beta, and d(C)=p². Let S be the join of the three view columns in a plane. Its intersection along the first column direction is exactly U_1+C: any vector assembled along that direction must cancel its second component, so the terms contributed by the second and third views both come from their mutual intersection. As C⊆W_beta, the modular identity gives

    (U_1+C)∩W_beta = (U_1∩W_beta)+C.

Set t=d(U_1∩C), w_beta=d(W_beta), m_beta=d(U_1∩W_beta). The sectional intersection with the address column has rank m_beta+p²−t. The three-view plane has rank 3p−t. Thus the full rank is exactly 3p−p²+w_beta−m_beta; no triple rank remains, even though the thresholds are now unequal.

## Integration

With independent G,G' ~ N(0,a), use the source law on the *pair* (G,W), W=(G+G')/2. Then w_beta−m_beta = P(G<b≤W+beta), whose integral is E[(W+beta−G)_+]. Also 3p−p²=2p+p(1−p); after the source rank-two subtraction, the centered 2p piece vanishes and the other integrates to sqrt(a/pi). Finally W−G is N(0,a/2). No coupling of all four input paths has been used. The argument is one-sided because a downward address shift need not contain C, and does not evaluate general nonparallel unequal shifts or arithmetic comparison.


## Extension: an entire exact half-space

Allow all four shifts: beta_i on the views, gamma on the half-scale address. In the notation above the exact formula throughout 2 gamma ≥ beta_2+beta_3 is
```
J = E max(X_1+beta_1,(X_1+X'_1)/2+gamma)
  + E max(X_2+beta_2,X_3+beta_3),
```
where the X's are centered independent normals of variance a. These are two separate pair integrals, not a joint realization of the source. At gamma=(beta_2+beta_3)/2, the two-input Gaussian average lies between the two shifted inputs at every realization. Their rank equality gives the gate C⊆W exactly as in the unshifted calculation. Monotonicity of W guarantees containment for the entire half-space. The rank then integrates as the sum of the two union tails (view 1 with address, view 2 with view 3).

Write J_* for this sum of pair maxima whether or not the shifts lie in the half-space. Off it, set d=((beta_2+beta_3)/2−gamma)_+. Then for all shifts,
```
0 ≤ J−J_* ≤ E[(d−|(X_2−X_3+beta_2−beta_3)/2|)_+]
           ≤ d²/sqrt(pi a).
```
To see the sign, the true sectional intersection (U_1+C)∩W maps modulo U_1 into C/(U_1∩C). Thus its mass is at most m_1+p_2p_3−t, the mass subtracted in the proxy J_*. It contains (U_1∩W)+(C∩W), making the pointwise error at most d(C)−d(C∩W). Inside W the two intersections U_i∩W, i=2,3, give d(C∩W)≥m_2+m_3−w. The deficit bound integrates to the displayed tent using the pair-with-average Gaussian laws: below the aligned plane the only mismatch is both views active and the address inactive. The normal in the tent has density at most 1/sqrt(pi a). In particular the parallel direction gives the same four independent quotas 1/2 at alignment as the [distinct-direction result](https://github.com/eliottcassidy2000/math/blob/1b836f067b8133512b97588a0c2c689fed6952d3/research/absolute-shtuka-source-xor-height-shift-hyperplanes-and-quota.md), but with the **opposite sign** of the proxy error and a one-sided exact region.
