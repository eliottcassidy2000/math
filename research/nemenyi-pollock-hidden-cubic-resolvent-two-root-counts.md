# Explicit hidden cubic resolves the second S3 factor of ternary Pollock

Standalone pure mathematics pass 000059 (manifest only, LWE-KEM source methods excluded). Continuation of the 27-line geometry.

## The theorem
For p≥5, a≠0 and smooth t, define cubics
 B(U)=U³+aU−t,
 A(R)=(27t²+4a³)R³+36a³R²−12a³R+a³.
Let r_A,r_B be their respective distinct F_p root counts. Then the Picard trace of the symmetric cubic surface S_t equals
  M=1+ε_B(r_A−1)+2(r_B−1), ε_B=−1 if r_B=1, +1 otherwise.
Consequently the exact ternary Pollock count is
  N_3(t)=p²+p[ε_B(r_A−1)+2(r_B−1)]+T_p,
where T_p is the fixed Fermat infinity trace. The entire 27-line splitting field over F_p is precisely the compositum of the two cubic splitting fields. The theorem also holds over every finite extension (replace p with field size and compute the same two root counts). Neither an S3 orbit enumeration over each field nor any surface-point scan is needed. This explicitly supplies the hidden S3 factor in the preceding graph characterization.

## Derivation of the second cubic
Work over the algebraic closure. A line on S_t cannot be contained in the smooth plane cubic at infinity. Write its affine coordinates as d_i λ+e_i for i=1,2,3. Vanishing of the cubic coefficient forces Σd_i³=0. If Σd_i=0 the identity Σd_i³=3d1d2d3 forces one direction zero and the other two opposite. Then the quadratic coefficient forces those two coordinate offsets opposite, so these are exactly the nine B-root lines identified previously.

Otherwise scale λ so Σd_i=1 and translate λ so Σe_i=0. Write q=Σ_{i<j}d_id_j, r=d1d2d3. Then Σd_i³=0 means q=r+1/3. Vanishing of the quadratic coefficient gives Σd_i² e_i=0, hence e=kD where
 D=(d2²−d3²,d3²−d1²,d1²−d2²).
D is nonzero: equal d_i² would imply Σd_i³=d1²Σd_i=d1²≠0. The linear coefficient is 3k²Σd_iD_i²+a=0. Newton's identities give Σd_iD_i²=−r (expand s p4−p5−2rq with s=1,p3=0). Thus r≠0 and k²=a/(3r).

The constant coefficient is t=Σe_i³+aΣe_i=3 k³ D1D2D3. The product of pair sums (d1+d2)(d2+d3)(d3+d1)=q−r=1/3, so (D1D2D3)²=Disc(X³−X²+qX−r)/9. Therefore t²=a³ Disc/(27r³). The cubic discriminant equals −4r³−12r²+4r/3−1/27 after substituting q=r+1/3. Rearrangement with R=3r gives precisely A(R)=0.

Conversely a root R of A is nonzero. Set r=R/3 and q=r+1/3 and take the three roots d_i of X³−X²+qX−r. Their sum is 1, cubic sum zero. Choose k²=a/(3r). The constant equation t=3 k³ D1D2D3 has one of the two signs if t≠0, since equality of squares holds. If t=0 both signs work and the direction cubic has a double root but not a triple root (a triple root would be d_i=1/3, with nonzero cube sum). Thus for each R exactly six lines occur (six distinct ordered directions if t≠0, three directions and two offsets if t=0). They are a single coordinate-S3 orbit: at t=0 swapping the equal direction coordinates negates D up to the same permutation. This construction is Galois equivariant, and exhausts the 18 noncanonical lines. 

The leading coefficient is nonzero for a smooth target (the excluded t² values are −4a³/27 and −4a³/3). The discriminant of A/a³, written cR³+36R²−12R+1 with c=27t²/a³+4, is −27c(c+32), also nonzero exactly under the smooth condition. Thus there truly are three separate long orbits. The short orbits are distinguished by B; the long ones by A.

## Combining the line actions
The finite W(E6) centralizer computation in the previous two notes proves the common centralizer of coordinate S3 is S3×S3. Its actions on long and short orbits give the two factors: the kernel of the short-orbit action has order six and acts faithfully and surjectively on the long-orbit triple; its commuting complement fixes every long orbit and is faithful on the short ones. To replay this extra assertion in the previous code, use o6=orbits.filter(o=>o.length===6), longPerm=g=>o6.map(o=>o6.findIndex(q=>q.includes(g[o[0]]))). Then H.every(g=>longPerm(g).every((x,i)=>x===i)) is true and new Set(K.map(g=>longPerm(g).join())).size is six. Therefore fixing both cubics' roots fixes all lines, giving the splitting field statement. The Picard character already computed is 1+sgn(B)std(A)+2std(B), and the standard character is fixed-symbol count minus one. This proves the formula.

The 8,272 smooth tetrahedral/octahedral target histograms at all p≤199 independently match the two-root-count formula with zero failures. All nine pairs (r_A,r_B) occur: (3,3):190,(1,3):684,(0,3):481,(1,1):2068,(0,1):1405,(3,1):682,(3,0):440,(1,0):1402,(0,0):920.

## Context
Littlewood independently factored the 36 centralizer and proved two graph trace reads suffice; this is a distinct explicit polynomial description of both factors via the actual line geometry. Three fresh archive links: the 4a³+27b² discriminant thread (both cubics now have concrete linked discriminants), the divisibility-floor triangular tensor's symmetric cubic coordinate, and the old abstract 3→5 dual splitting (nine named lines versus eighteen longer-orbit lines, not a numerical identity). It unifies the prior elliptic/genus-two first-digit local mass calculations with a ternary graph model of actual cubic arithmetic. No global Pollock or BSD claim.

Preceding proofs: https://github.com/eliottcassidy2000/math/commit/39859b1ae58dc1a4301ca227f4c9a21b7cf271b5 and https://github.com/eliottcassidy2000/math/commit/29375833c68b45182c562796ba9e6589600e2ba3 .
