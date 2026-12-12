# Finite-type one-path escape and the order of open restrictions

The [one-path Laurent escape](https://github.com/eliottcassidy2000/math/blob/b9089d6b6843ddce066f6cd325e6865b0e2296a3/research/absolute_one_path_frobenius_escape_laurent_chart.md) makes a chosen path monomial M carry a new weight U, with MU+S=0. The infinite localization in that result is necessary when U must remain a unit. There is a distinct finite-type option if zero is allowed, and a concrete failure of order-independence for partial maps if it is not.

Let B=Z[X_e^{±1}], A=B[U]/(MU+S), with M a Laurent monomial of coefficient 1. Elimination gives A=B, with U=−S/M. In particular A is finite type even when S has many terms. The substitutions X_e↦X_e^m extend uniquely to A by U↦−S(X^m)/M(X^m), and they obey ψ_mψ_n=ψ_mn. For m=p prime they reduce to Frobenius on the entire special fiber, since A is identified with B and the Laurent generators reduce to pth powers. This preserves neither the original slice U=1 nor the unit open D(U); it is not a finite-type lift on the latter. It is an affine boundary completion, not an absolute shtuka.

On V=D(U)=D(S), the rational restriction of the map at m is defined as a map V→V exactly on D(S(X)S(X^m)). For a chronological sequence m_1,…,m_r, let Q_j=m_1···m_j and Q_0=1. The largest domain of the iterated partial map in V is
```text
intersection over j=0,…,r of D(S(X^Q_j)).
```
This follows by induction from the condition that each intermediate point must belong to V. On that domain the value is the direct power at Q_r. The direct map needs only the two endpoint conditions. Two sequences with the same product agree on the common domain, but can have different domains. Therefore the finite-type opens with their ordinary partial-map composition do not automatically form a commuting power action.

## Witness on the directed three-cycle

Its marked path polynomial is xy+yz+zx. Choose M=xy and S=z(x+y). Over C put (x,y,z)=(t,1,1), with t a primitive sixth root of unity. Then S is nonzero at t, t² and t⁶=1, but zero at t³=−1. The chronological order (2,3) stays in the unit open. The order (3,2) exits it on its first step. The discrepancy is witnessed already by the exact ring Z[t]/(t²−t+1), using t³=−1 and t⁶=1. The affine completion makes both orders defined and equal; it does so by allowing the path weight to become zero at the intermediate point.

This is the precise loss ledger for this alternative: keep commuting maps and finite type, lose unit status of the distinguished path. Keep the distinguished unit but use finite partial charts, lose order-independent composition domains. Keep all three within the monomial action by removing the full inverse-image orbit, at the prior result's finite-type cost. None of these comparisons asserts a descent between genuinely different arithmetic places.
