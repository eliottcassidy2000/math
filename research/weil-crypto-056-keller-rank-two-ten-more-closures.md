# Ten additional four-layer rank-two chambers closed; chain boundary classified
Session 056. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000056-decoding-to-lwe/README.md) only; independent pure algebra. Chart numbering from [054](https://github.com/eliottcassidy2000/math/commit/68e391308cc9e6b51f7f2872bdfef089e144deff), [055](https://github.com/eliottcassidy2000/math/commit/dd22a93ee5f0a46a62ee35d3cfbd3fbb9af27e2a).

**Result.** Charts 2,3,4,6,7,14,17,19,25,27 all force shear. Together with 055, 23 of 27 force shear. Chart 11 is completely classified: besides shears the only maps are the conjugates of the stated quadratic-after-higher-degree composition at a=1. Only 1,5,10 remain unresolved at rank two. Rank-three charts are not covered.

All arguments normalize one trace/self-determinant isolated shear to S=(0,P(x)); every field with isolated cross with S has first coordinate depending only on x. Call these fields constrained. If every field is constrained, the full map is triangular and normalization plus determinant one makes it shear.

## 1. Nested trace collisions: charts 2,6,14
Use names A,W,D,S for the four fields. The only degree collisions are trace W = det A, trace D = cross S,W. Only W is not already constrained; the cross A,D and A,W are isolated, and det W,det D isolated. Trace A isolated. This pattern is chart 2 (A=a,W=b,S=c,D=d), 6 (A=a,W=c,S=b,D=d), 14 (A=b,W=c,S=a,D=d).
As A constrained and trace-free, put A=(p x^n,−pn x^(n−1)y+q x^n). If p=0, A is itself a vertical shear. Trace W=0 and det W=0, so W is shear, and the isolated cross with A makes it parallel. Done.
If p≠0, det D=0 and D constrained. If D1≠0 then D2 proportional to D1, and both are pure powers of x. The cross A,D=−pn x^(n−1) D1_x≠0, impossible. Thus D1=0 and cross A,D=pn x^(n−1) D2_y=0, hence div D=0. Now cross S,W=0 and all fields are constrained.

## 2. Self-det plus mixed-det collision: seven charts
The only collisions have shape trace B=det A, cross S,W=det V, where V is distinct from A,B,S,W except that W is A or B. The notation means the four fields are S,A,B,V, with W equal to A or B. Trace V isolated and V constrained, so V=(v x^l,−vl x^(l−1)y+w x^l), det V=−v²l² x^(2l−2). If det V=0 then cross S,W=0 and all fields constrained.
Otherwise cross S,W cancels a nonzero pure x monomial. Since S=(0,P(x)), W1_y is a nonzero pure x power, so homogeneity gives W1=gamma x^(n−1)y+delta x^n (gamma≠0,n=deg W≥2).

### W=A
Charts 3 (S=d,A=a,B=b,V=c), 7 (S=d,A=a,B=c,V=b), 17 (S=c,A=a,B=d,V=b), 27 (S=a,A=c,B=d,V=b).
Trace A=0, so A2=−gamma(n−1)/2 x^(n−2)y²−delta n x^(n−1)y+U x^n.
The coefficient of x^(2n−4)y² in det DA is −gamma² n(n−1)/2≠0. (This includes n=2.) But det B=0 and B constrained. If B1≠0, B2 proportional to B1 and pure x, hence trace B cannot cancel this mixed term. If B1=0, cross A,B={A1,B2}=0 is isolated. Since deg B=2n−1, gcd(n,2n−1)=1; the bracket forces A1 pure power of a single linear form, impossible with its two distinct factors x and gamma y+delta x. Thus det V must have been zero.

### W=B
Charts 4 (S=d,A=a,B=b,V=c), 19 (S=b,A=a,B=d,V=c), 25 (S=a,A=b,B=d,V=c).
A is constrained and trace-free, so det A is pure x, hence trace B pure x. det B=0 and B1 has the mixed form above, so B2 is proportional to B1. But trace B then includes the nonzero term gamma(n−1)x^(n−2)y (the derivative B2_y is pure x), impossible. Thus all fields constrained.

## 3. Chart 11 boundary classification
By 055 its only nonshear possibility is when the nonrepeated shift equals one. Swap ordering to let the repeated shift be s≥3 and the nonrepeated shift 1. Choose independent shear coordinates A=(0,A0 x^(s+1)), B=(B0 y²,0); parallel gives shear as before. Let alpha=A0(s+1), beta=2B0, Q=alpha beta. The same chain equations used in 055 yield
C2=U y^(s+2),
C1=Q/(s+1)x^(s+1)y−U(s+2)x y^(s+1)+V y^(s+2),
D1=D0 x^(2s+2),
D2=alpha U(s+2)/(s+1)x^(s+1)y^(s+1)−U²(s+2)²/beta x y^(2s+1)+W y^(2s+2).
In div D=alpha x^s C1_y, comparing x^(s+1)y^s gives alpha U(s+2)=−alpha U(s+2)(s+1), so U=0. The remaining mixed x^s y^(s+1) and pure y^(2s+1) terms give V=W=0. The pure x term yields D0=A0² B0. Therefore F=(x+B0(y+A0 x^(s+1))², y+A0 x^(s+1)), precisely the invertible composition (or coordinate-swapped version). All coefficients and shifts are forced; no other nonshear on this chart.

## Structural links
[Three-layer classification](https://github.com/eliottcassidy2000/math/commit/ac432f6bfa73bacc8583cc4cb3436d54f0877a03), [radial interpolation](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/planar_keller_frobenius_radial_interpolation_weil_20261210.md), [sum-free two-layer theorem](https://github.com/eliottcassidy2000/math/blob/main/research/planar_keller_two_nonlinear_degree_layers_are_shears_20261214.md). The named self-det/trace chains are the polynomial counterpart of the peer's signed ternary mate receipts: a local zero return forces the next layer to be constrained, rather than simply reducing a numerical rank.
