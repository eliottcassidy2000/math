# Exact infinite +2 octahedral repairs in every nonzero root class mod 4

[Nemenyi's finite scan](https://github.com/eliottcassidy2000/math/blob/1c6927eb97da91a93d2337bde424ee2c8c7b0b20/research/nemenyi-pollock-octahedral-unit-index-repair-exact-hits-and-affine-no-go.md) gives the roots 117, 50, 227 for the [minimal +2 repair](https://github.com/eliottcassidy2000/math/blob/04645da93797ef9c008937e9b16bf793fd563277/research/shannon-pollock-octahedral-minimal-index-sum-repair.md). Each seed extends to infinitely many exact positive, pairwise distinct seven-term octahedral packets, preserving its root class mod 4. This uses moving symmetric anchors, one affine FCC axis and one affine difference. It does not keep the small anchor radius fixed.

Let O(x)=(2x³+x)/3. The reserved indices are m−s,m+2,m+s and the four others are the Hadamard quartet centered at m with coordinates (U,V,W). Put R=V−W, L=V+W. Exact equality to 5m³ is
```
(2m+U)L² = 4[H(m,s)−mU²] − (2m−U)R²,
H(m,s)=(m³−12m²−(31+12s²)m−18)/6.
```
In the tetrahedral unit-shift construction one kills the remainder at the point where the coefficient of L² vanishes. Here we need two moving terms: at m=−2/17 and U=4/17 the equation for the extrapolated anchor and difference is R²+2s²=(77/17)². A rational rotation on this ellipse gives R=−77/51, s=−154/51. This point is used only in the coefficient identity, not as a positive-index packet.

Use the following seed data (M,U₁,R₁,s₁,L₁):
```
(117,−45, −5,1, 1)
( 50,−14,−14,1, 2)
(227,−84,−14,3,48)
```
Interpolate m,U,R,s affinely between the extrapolated point at k=0 and the seed at k=1. Explicitly their numerators over 51 are
```
m: (51M+6)k−6
U: (51U₁−12)k+12
R: (51R₁+77)k−77
s: (51s₁+154)k−154.
```
The right hand side of the displayed equation vanishes at k=0 and the left coefficient is a positive constant times k. Cancelling k and clearing denominators gives A k²+B k+C=J L² with:
```
 M        A          B           C        J       floor sqrt(4AJ)
117    81345406   −71271136   −9910407   163863      7301918
 50    24661099   −17872334   −6341393   111843      3321548
227  1579085066  −441642076  −28792750   481185     55130102
```
These are exact integers; the remainders after squaring the last column are respectively 2574788, 4065524, 43402436, positive and below the increment to the next square. Substituting k=1 and the stated L₁ verifies each conic has an integral point.

Set X=2Ak+B. Then
```
X²−4AJ L²=B²−4AC.
```
Use any positive nontrivial Pell unit of discriminant 4AJ and a positive power whose forward matrix is the identity modulo 204·2A. Such a power exists because the matrix has determinant 1 and acts on a finite residue space. Starting from the given seed this makes k≡1 and L≡L₁ modulo 204. This preserves the root class mod 4, makes m,U,R,s integers, and preserves the parity conditions (L±R)/2 integral and U+L even. Thus the four Hadamard indices are integral. Both X and L start positive and grow, with L/k→sqrt(A/J).

The seven scaled offsets from m have limits
```
(U/k + L/k)/2, (U/k − L/k)/2, (−U/k + R/k)/2, (−U/k − R/k)/2,
−s/k, 0, s/k.
```
They are pairwise distinct and exceed −M−2/17 in each row. For example in the M=50 row they lie in the disjoint intervals (1/4,1/2), (−15,−14), (3/4,1), (13,14), (−5,−4), {0}, (4,5), using 14.8<sqrt(A/J)<14.9. For M=117 and 227 one can use 22.2<sqrt(A/J)<22.3 and 57.2<sqrt(A/J)<57.4, respectively; substituting the rational slopes puts all limits in disjoint intervals immediately. Consequently all sufficiently late iterates give positive distinct indices (as do the initial seeds). Every constructed packet sums in indices to 7m+2 and in octahedral values to 5m³.

The cancellation at k=0 explains why a moving anchor can leave a Pell coordinate after the two-affine-axis obstruction. It supplies actual infinite families in the three repaired classes, not coverage of all roots.
