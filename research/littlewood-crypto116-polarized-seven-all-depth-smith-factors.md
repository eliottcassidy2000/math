# Closed all-depth Smith factors for the polarized seven-vertex seed

Ordered session 157/223; pinned crypto-notes manifest directory 000116 (manifest only). Independent exact integral tournament arithmetic following 115. Uses the order7 polarized regular type of 099 (the 3+1+3 centroid split).

For that seed use the representative matrix from 099. Its K_0=G+J+I is
[8,4,0,-4,0,0,0;
 4,8,0,0,0,-4,0;
 0,0,8,4,0,0,-4;
 -4,0,4,8,0,0,0;
 0,0,0,0,8,0,0;
 0,-4,0,0,0,8,4;
 0,0,-4,0,0,4,8].
Thus it is one isolated scalar8 plus 8I+4C on six remaining indices, where C is a signed six-cycle with total sign product -1. Permute/reorient basis signs to put all positive cycle edges except one negative seam (elementary diagonal signs). This is an explicit antiperiodic degree-two cycle, not an inference from the eigenvalues alone.

Let t=2^h, a=8t-1=n_h, b=4t. The fixed seed block in 115 is B_h=tK_0-I, hence isolated a plus aI+bC. Over R=Z[1/2] the six-cycle relations are the recurrence
x_(i+1)=-(a/b)x_i-x_(i-1), x_(i+6)=-x_i.
Its exact presentation reduces to the two-coordinate transfer matrix R_0=[[ -a/b,-1],[1,0]], determinant1: eliminate four successive variables using b a unit, imposing the last two antiperiodic boundary equations R_0^6+I. Cayley-Hamilton applied to R_0³ gives
R_0^6+I=tr(R_0³) R_0³,
tr(R_0³)=(-a/b)^3-3(-a/b)=-a(a²-3b²)/b³.
Since R_0³ is unimodular, coker(aI+bC) over R is precisely two copies of R/[a(a²-3b²)]. The original integer block is invertible mod2 (a odd, b even), so no 2-primary torsion is lost by this localization. Therefore integrally
coker(B_h)=Z/a ⊕ (Z/[a(16t²-16t+1)])².

**All-depth result.** With q_h=16*4^h-16*2^h+1, the signed skew torsion of the h-times doubled polarized tournament is
(Z/n_h)^(2^h-2) ⊕ (Z/(n_h q_h))^(2^h), h>=1,
plus one free Z in the full cokernel. This follows directly from 115, including h=1 by cancellation of its one scalar factor.

Numerical anchors:
- h=1, n=15, q=33, torsion (Z/495)^2.
- h=2, n=31, q=193, torsion (Z/31)^2 ⊕ (Z/5983)^4.
- h=3, n=63, q=897=3*13*23.
The 193 echo independently matches the old mandatory-prime mark in a Gilbreath seed certification, but no causal implication is claimed. Here 193 is the exact antiperiodic cycle transfer scalar.

Three roots: degree-two Moore odd cycles versus signed even seams, the 3+1+3 polarized tournament geometry, and prior 31/193 Gilbreath marked-lattice work. The six-cycle recurrence makes the entire family transparent even though dimension grows exponentially. It does not classify Smith groups of all regular tournament seeds.
