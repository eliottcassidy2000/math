# The exact determinant-distortion budget of a tournament frieze

The [four-face Pfaffian test](https://github.com/eliottcassidy2000/math/blob/eadf470f5946289f97f38066415d254fabe5b3a7/research/tournament-simplex-frieze-pfaffian-and-mc3-ternary-return.md) asks which tournament signs can fit one plane, without preserving the unit magnitudes. The next question is quantitative: how much must the edge magnitudes move away from one? There is an exact answer at every size, from the same determinant diamonds.

For n≥3, suppose real vectors v_i have all pair determinants nonzero. The spread R is the largest absolute pair determinant divided by the smallest. Then the sharp bound is
```
R ≥ max_{1≤r<n} sin(rπ/n)/sin(π/n).
```
Equally spaced projective directions attain it; take v_i=(cos(iπ/n),sin(iπ/n)) for i=0,...,n−1. If a particular tournament is imposed, the same optimum holds for every switching-transitive tournament (relabel and negate the vectors as necessary). For the other tournaments no one-chart realization exists at any distortion.

**Gluing all diamonds on the same cyclic order.** Put the projective rays in order modulo π, and let D(i,j) denote the absolute determinant. Let g_r be the geometric mean of the n values D(i,i+r), with indices taken cyclically. Then g_r=g_{n−r}. For 2≤r≤n−2 the cyclic quadruple i,i+1,i+r,i+r+1 gives, even across the origin seam,
```
D(i,i+r) D(i+1,i+r+1)
 = D(i,i+1) D(i+r,i+r+1) + D(i,i+r+1) D(i+1,i+r).
```
This is the positive Plücker relation: switch signs to put the four rays in a common angular interval of length π. Taking geometric means and applying the inequality GM(X+Y)≥GM(X)+GM(Y) gives g_r²≥g_1²+g_{r−1}g_{r+1}. The inequality follows from Hölder or from concavity and positive homogeneity of GM.

Set x_r=g_r/g_1 and b_r=sin(rπ/n)/sin(π/n). The exact sine identity is b_r²=1+b_{r−1}b_{r+1}, with b_1=b_{n−1}=x_1=x_{n−1}=1. If the minimum t of x_r/b_r were less than one, it would occur at an interior index r, where
```
t² b_r² = x_r² ≥ 1 + t² b_{r−1} b_{r+1}.
```
Subtraction gives t²≥1, impossible. Thus g_r/g_1≥b_r for every r. Since g_r≤max D and g_1≥min D, this proves the spread bound. Crucially, keeping only unrelated tetrahedral checks does not give the sine: the geometric means share *one* cyclic ray order.

After freely scaling the determinants, the smallest uniform absolute error from the ±1 tournament matrix is (R−1)/(R+1). For four vertices, R=√2 and the error is 3−2√2. For five vertices, R=φ and the error is √5−2. On the canonical equal-spaced four and five simplices the two determinant lengths therefore recover the earlier pseudo-doubling and golden frieze ratios as optimal packing constants, rather than as numerology. At n even the optimum is csc(π/n); at n odd it is 1/[2 sin(π/(2n))]. Rational ray charts approach the bound by approximation, and integral ray charts approach the same spread by common rescaling.

The theorem applies to any fixed normal projection of a rank-three cut geometry when all pair determinants are nonzero. It does not replace the actual cut objective, compute Hamiltonian paths, or identify the finite MC3 cycle-return clocks with real lengths.

## Equality: exactly when the alternate-label stretch survives

Up to common scaling and an oriented linear frame change, the optimal chart is unique unless n≡2 mod 4. In that remaining case the full family is obtained from the regular directions by multiplying alternating labelled vectors by t and t⁻¹, with
`cos(π/n) ≤ t² ≤ sec(π/n)`.

To prove this, equality in the spread bound first forces g₁=min D and g_r=max D at a maximizing r, with x_r=b_r there. The comparison inequality then forces equality at both neighboring ratios, inductively giving x_s=b_s everywhere. In particular all adjacent D are identical; normalize them to one. For n≥4, equality of geometric means at r=2 forces the r=2 crossing products to be constant: the first summand is always one and equality in GM(X+Y) requires the two positive sequences proportional. Thus D(i,i+2) alternates between positive values with geometric mean 2 cos(π/n). For n odd the two alternate values coincide. For n even, rescale alternate signed vectors by t and t⁻¹ to make this coefficient constant while preserving the adjacent determinants. Choose signed cyclic lifts v_(i+n)=−v_i. In this normalized marking the recurrence is literally v_(i+2)=2cos(π/n) v_(i+1)−v_i. The first two vectors determine the entire regular chart via a common determinant-preserving linear change. At n=3 simply use the three equal determinants and the same recurrence.

Undoing the rescaling, odd distances stay unchanged, while even distance determinants get factors t² and t⁻². If n≡0 mod 4 a maximal distance n/2 is even, so a nontrivial factor increases the maximum: t=1. If n≡2 mod 4, distance n/2 is odd and the largest even-distance magnitude in the regular chart is cos(π/n) times the maximum. This gives the stated interval as the necessary upper constraints. It is sufficient for the lower constraints too, since the smallest even-distance magnitude is 2cos(π/n) and 2cos²(π/n)≥1 for n≥6. Hence this is a physical alternate-label freedom living precisely in one modulo-four class; it is not an extra global Gram orientation.
