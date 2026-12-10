# Exact local–global test for two finite quadratic Habiro repairs (2026-12-10)

**Proved in the ordinary arithmetic restriction model.** Let \(A_K\) be the dyadic analytic comparison restricted to a number field \(K\), as in [Shannon's finite Artin repair](https://github.com/eliottcassidy2000/math/commit/8ca711cd4c8798d56b92fa5382e56bff9344cb4d). Let \(a,b>0\) be rational numbers whose classes \(\alpha,\beta\) over \(K\) are nonzero. Adjoin the two degree-two permutation algebras from \(K(\sqrt a)\) and \(K(\sqrt b)\) by taking their product with \(A_K\). Its unit-fiber exponent is **three exactly when some finite place \(v\) satisfies**
\[
 \alpha_v=\beta_v\ne0,\qquad \alpha_v^2\ne0.
\]
Otherwise the exponent is **two**. Thus the mixed global cup need not vanish for the joint repair to drop to two. This result concerns these comparison algebras, not a construction of an absolute shtuka.

## Local square calculation, including dyadic places

Work over \(k=\mathbb F_2\); write \(B_\alpha,B_\beta\) for the two permutation algebras, \(B=B_\alpha\oplus B_\beta\) for their underlying module, and \(C=B/k\) for the quotient by the diagonal unit. The unit-fiber map for the finite product is its extension class \(e:C[-1]\to k\). Projection to either factor gives \(C\to k\), so \(e^2\) is the pullback of any of \(\alpha^2,\alpha\beta,\beta^2\) along the corresponding projection of \(C\otimes C\).

A split factor yields a local unit retraction immediately. When the two local characters are the same and nonzero, a nonzero square witnesses nonvanishing even for the joint product with \(A_K\): the common local degree-one class is killed in both finite factors and in the analytic factor (it is the restriction of a rational class killed there), so it factors through the joint fiber. If its square vanishes, projection to one finite factor makes the joint square zero.

Now suppose the characters are distinct and both nonzero over a finite completion \(F=K_v\). In \(C\) there is a basis \(u,v,w\) with
\[
 gu=u,\qquad gv=v+\alpha(g)u,\qquad gw=w+\beta(g)u.
\]
Indeed the two constant elements of the permutation summands become equal after quotienting by their sum. Put \(D=C\otimes C\). Every invariant in \(D\) has all coefficients of \(v\otimes v,v\otimes w,w\otimes v,w\otimes w\) equal to zero. For example an element with \((\alpha,\beta)=(1,0)\) tests the \(v\)-row of that coefficient block by taking the \(u\otimes\langle v,w\rangle\) part of its difference; one with \((0,1)\) tests the \(w\)-row. The other terms only give differences in \(u\otimes u\) or the opposite component and cannot cancel those row tests.

Consequently every pair of quotient projections \(D\to k\) vanishes on invariants. For a finite local field completion in characteristic zero, [Tate local duality for finite modules](https://www.jmilne.org/math/xnotes/Tate100.pdf#page=3) pairs \(H^2(F,D^*)\) perfectly with \(H^0(F,D)\) (the Cartier dual agrees with the linear dual for these modules, since \(\mu_2=k\)). By naturality the pullback of any scalar cup along such a projection is zero. So the *finite* product square vanishes locally for distinct characters, even if their local mixed cup is nonzero. This is why checking only the scalar cups misses the drop.

## Global argument

The first power is nonzero: each nonsplit global quadratic orbit has even size, and \(A_K\) has no unit retraction in the arithmetic model. The cube vanishes by the finite real-place repair because both positive labels split at each real place. The local condition gives the asserted lower bound three.

For the converse, when \(\alpha=\beta\) globally the single comparison and the Brauer local–global principle suffice. Otherwise put \(L=K(\sqrt a,\sqrt b)\), with quotient \(G_K/G_L=C_2^2\), which acts on \(D=C\otimes C\). If some decomposition group maps onto this quotient, then \(\Sha^1(K,D)=0\). In fact a locally trivial cocycle becomes a locally trivial homomorphism after restriction to \(G_L\), because \(G_L\) acts trivially; it is zero there by Chebotarev applied to its finite image. The original class inflates from \(C_2^2\). Restrict at the place with full image and use the injection of inflation in degree one to see that the inflated class was zero. By [Poitou–Tate duality](https://math.stanford.edu/~conrad/BSDseminar/refs/MilneADT.pdf), the kernel of localization in \(H^2(K,D^*)\) is dual to \(\Sha^1(K,D)\). In the absence of the local obstruction, the preceding calculation makes \(e^2\) locally zero everywhere, so it is zero globally. Projection from the analytic-plus-finite product to the finite one carries over the upper bound two.

If no place has full image in \(C_2^2\), at every place at least one character is zero or they are equal. In the absence of the same-square obstruction the mixed scalar cup is therefore zero everywhere. Brauer local–global implies \(\alpha\beta=0\), and factoring the two copies through the two distinct projections gives the same upper bound. This handles the case where the localization kernel for more general coefficients cannot simply be assumed zero.

## Distinguishing examples over the rationals

* \(a=3,b=7\): each single comparison has exponent three (self-cups detected at 3 and 7 respectively), and their mixed cup is **nonzero** at 7 (3 is a nonsquare residue unit and 7 a uniformizer). Nevertheless the joint exponent is two. At 3 the character of 7 splits, at 7 the two characters are distinct, and at 2 their ratio is 5 mod 8, hence nonsquare. Away from 2, 3 and 7 both parameters are units at odd places, so any equal nontrivial character is unramified and has square zero. They split at the real place.
* \(a=3,b=21\): the ratio 7 is square over \(\mathbb Q_3\), so the common character has nonzero square there. The joint exponent is three.

For any finite family of these comparisons the same **local** rule follows: an available split factor gives local exponent one; if all are nonsplit and at least two characters differ, their two-factor calculation gives local exponent two; if they are all equal, the quadratic norm test decides two versus three. The global proof here is for two factors; it does not assert that every larger family is governed solely by its local exponents.
