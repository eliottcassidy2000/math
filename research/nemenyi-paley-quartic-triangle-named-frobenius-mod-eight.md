# A quartic Paley triangle and one count bit give named Frobenius mod 8

Let q≡1 mod 8, and let E over F_q be a split cubic with ordered roots a,b,c and with full rational 4-torsion. Thus the three root differences are squares. Put ε_ij=0 if the difference i−j is a fourth power and ε_ij=1 otherwise. These are undirected marks because −1 is a fourth power. In the ordered two-torsion basis T_a=(a,0), T_b=(b,0), use any compatible 8-torsion basis reducing to it by multiplication by 4. The reduction of Frobenius modulo 8 is exactly I+4A, where
```
u = ε_ab+ε_bc,    v = ε_ab+ε_ac,
d = (#E(F_q)/16 mod 2) + uv,
A = [[d,u],[v,d]]                      (over F₂).
```
Thus the name of the two-torsion basis is enough to name the mod-8 operator; there is no hidden dependence on the chosen 8-torsion lift. The [prior same-spectrum pair](https://github.com/eliottcassidy2000/math/blob/baf1f01cd9247c57376d7ff50fb2bb29c1dd6de4/research/shannon-paley-extension-twist-product-and-scalar-depth-dichotomy.md) separates immediately at this refinement of the square graph. This is finite-field torsion information, not a rational-rank or cryptographic claim.

## Off-diagonal entries from the root marks

For T_a choose a rational half Q_a with x=a+rs, r²=a−b and s²=a−c. Choose R with 2R=Q_a. Then the mod-8 Frobenius deviation Frob(R)−R is A(T_a). By the explicit [Bekker–Zarhin square-root halving formula, Remark 2.2](https://arxiv.org/pdf/1702.02255#page=4), the halves of Q_a are indexed by three square-root signs subject to their fixed product. Translation by T_i flips the two signs at the other roots and keeps the sign at i. Thus the sign of Frob on the square root of x(Q_a)−a is positive exactly when the coefficient of T_b in A(T_a) is zero. Since x(Q_a)−a=rs, its square character is (−1)^(ε_ab+ε_ac); this gives v. Interchanging a and b gives u. These marks do not depend on signs of r,s, since −1 is square.

## The remaining scalar bit

The Weil pairing gives det(Frob)≡q≡1 mod 8, hence tr A=0 and both diagonal entries are d. On the 2-adic Tate module write Frob=I+4Ā, where reduction of Ā gives A. The point count is det(I−Frob)=16 det Ā, so its parity after dividing by 16 equals det A=d+uv. Changing the lifted basis by a matrix congruent to identity mod 2 keeps A modulo 2 unchanged. This proves the named formula.

One can replace the point-count bit by a local square test if desired. The sign on the square root at b for the same Q_a determines the coefficient d of T_a in A(T_a); the difference at b is r(r+s). It is not necessary to know two independent half-lift answers.

## Consequences and checks

- Full rational 8-torsion holds exactly when the three quartic edge marks agree **and** #E(F_q) is divisible by 32. When the edges agree but the count has valuation four, the mod-8 operator is 5I and the two root-factor exponents at the base are (2,2).
- At q=73, the Legendre pair λ=4 and 9 has the same twist counts 64 and 84 and all-square root graphs. In the marked basis for roots 0,1, their mod-8 deviation operators A are respectively [[0,1],[0,0]] and zero. The first has one nonzero fixed basis direction at the halving layer, the second has both. At λ=2, all three quartic marks agree but #E=80; its operator is A=I. Thus one can see nilpotent, zero, and nonzero scalar behaviors on the same square-graph rail.
- If q≡9 mod 16 the determinant bounds scalar depth by three. In that lane, the quartic triangle together with the symmetric twist-product valuation determines the exact smaller exponent of the richer base side and consequently both even-extension factor exponents, whenever full 4-torsion holds on that side. The poor base side has valuation two, so the required count parity is already in that symmetric product. For higher determinant depth the mod-8 result remains only one layer.
