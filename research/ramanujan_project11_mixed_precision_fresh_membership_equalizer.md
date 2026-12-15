# Mixed precision in the fresh-stage equalizer: the output is named, the witnesses are not

The [sharp output guard](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e6ee3030d75d6b5a323ed91ff4ec9929be0f6552/sources/post-factor-kernel-output-sharp-guard-digits.md) treats uniform constraint and output depths for one fixed presentation. Here is an exact criterion if each checked equation has its own precision and several outputs, or selected witnesses, are retained jointly.

## Read the actual Lean interface first

In [StageMembershipLifting.lean, lines 66–79](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/efefbbd2a8412928ebe6e649964f1e05a4f5bcb9/Edition/P/ExplicitBounds/S/StageMembershipLifting.lean#L66-L79), the named fresh polynomial P is input. The conclusion names its weighted homogenization and the corresponding homogenized polynomial's membership in the lowered null space. It does not return or prescribe the coefficients of its separate membership witnesses. In [VanishingFromLoweredSystem.lean, lines 43–59](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/efefbbd2a8412928ebe6e649964f1e05a4f5bcb9/Edition/P/ExplicitBounds/V/VanishingFromLoweredSystem.lean#L43-L59), the induction splits old plus fresh, proves the old evaluation zero, then consumes exactly those two properties of the fresh term to transfer evaluation. The input lift of the evaluation **point** is congruence-marked (line 43); that is a separate requirement, not a marking on the factor-membership coefficients. Finally [Integration/Vanishing.lean, lines 153–162 and 180–185](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/efefbbd2a8412928ebe6e649964f1e05a4f5bcb9/Integration/Vanishing.lean#L153-L185) has a simultaneous intersection over f and vanishing for each resulting polynomial. One may forget the *particular coordinates* of witnesses at this interface, but cannot forget that all factor cuts must hold on the **same fresh polynomial**. This source reading does not construct the common integral presentation or verify a modified Lean proof.

## Exact criterion for mixed depths on a fixed presentation

Over R=Z_p let A: R^n→R^m be the constraint, P: R^n→R^j the reported output, and K=ker A. Equation i is checked modulo p^(u_i), and output tolerance is a full lattice Λ⊂R^j (e.g. coordinatewise target depths). Let D be diagonal with p^(u_i) on its diagonal. All approximate solutions have a common-kernel realization of their reported output exactly when
```
(R^n + P^T Λ^∨) ∩ {f : f(K)⊂R}
          ⊆ R^n + A^T D^(−1) R^m ,
```
where Ɣ^∨ means the R-valued dual lattice in the fraction vector space, and f ranges over rational p-adic row functionals. This is a lattice inclusion, not an inclusion of saturated rational spans.

Indeed the allowed approximate input lattice is {x∈R^n:Ax∈D R^m}, whose dual is the right side. Realizable outputs require x∈K+{y∈R^n:Py∈Λ}. The dual of this sum is the intersection on the left. The rectangular dual formula follows by taking the dual of the span of R^n and the rational rows defining the integrality conditions, then dualizing once more. Full lattices are reflexive, so inclusion is equivalent to the claimed condition. This gives a direct Smith or Hermite check for every proposed row allocation. With one common output depth and one common input checking depth it specializes to the earlier sharp guard.

## A three-mark failure of separate repairs

Let R^5 have variables (x,y,w,s,t), constraint A=(p^4 s,p²t), and report (x,y,x+y+p²w+s+t). Any one or two reported coordinates can be matched by a genuine kernel vector exactly, with no checked digits at all. The full report can be matched modulo p^(h_1),p^(h_2),p^(h_3) precisely when the error s+t is divisible by p^b where b=min(2,h_1,h_2,h_3). Indeed on the kernel the third output minus the other two is in p²R, and the three permitted corrections add the ideal p^min(h_1,h_2,h_3)R. Thus with b>0 the two exact depths required on the check rows are 4+b and 2+b respectively: failure is witnessed by the corresponding coordinate alone, regardless of how far the other row is checked. The obstruction is an integral joint relation; saturation or separately lifting every pair deletes it.

This parallels the [marked Frobenius distinction](https://github.com/eliottcassidy2000/math/blob/51e26d2cdaddf78825035afa23d8b5e73a7845e4/research/ramanujan_ulam_frobenius_frozen_probe_descent_test.md): numerical tests that forget the common witness cannot certify a marked transport. Here the criterion is purely integral linear algebra on a stipulated presentation, not Gaussian flag addition or a construction over Spec Z.
