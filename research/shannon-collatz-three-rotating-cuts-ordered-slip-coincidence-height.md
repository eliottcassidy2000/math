# Three rotating cuts: ordered slips, two exact coincidence phases, and the integer height fence

This extends [Levchenko's rotating-cut manuscript](https://github.com/pml777/collatz-cycle-bound/blob/main/paper/grid_bound.tex), [Euler's uniform cut error](https://github.com/eliottcassidy2000/math/blob/9b2a716827881d2605fb3cdad8f284a79654b9d7/research/euler-collatz-rotating-cut-uniform-guard.md), and [Kaczynski's phase occupancy](https://github.com/eliottcassidy2000/math/blob/604c11b73d28112807ad6ab3aef3de6d306fcb3d/research/collatz-rotating-cut-farey-phase-slip-occupancy.md). The statements about the shortest possible cycle assume the reported finite tests; this is not an exclusion of that cycle.

Put D=2^71, P=1193652440098, H=753110839881, Q=q_2=2605281674813. The three manuscript pairs satisfy q_j H-h_j P=1 and q_(j+1)-q_j=P, h_(j+1)-h_j=H. For a step with parity e, define the nonnegative slack delta_j=s_j+q_j e-h_j-s_j'. For a period (t,k)=(Q+vP,h_2+vH), the three totals are (v+2,v+1,v). On the shortest candidate v=0, delta_2=0 everywhere. The conclusions are:

* The two coarse slips are separate, arriving in windows [1193652440099,1302640837407] and [2496293277505,2605281674813]. The medium slip arrives between them (inclusive).
* If a coarse slip and medium slip coincide, their arriving phase is **exactly 1193652440099 or 2605281674813**, not any other point in the two wide windows.
* Either coincidence requires a source cut at level at least 6. In the first case the integer input is at least D*3^6=1721302583005985680392192, in the second it lies near twice a level boundary. This last assertion uses integrality, not just the phase model. No low-level sweep is needed to establish these restrictions.

## Common state and ordering

Write X=4x+1, y=log_3(X/(4D)), R=s_2-Qy, w=P s_2 mod Q. The ideal logarithmic cut error is less than 2^-85 (Euler), hence every s_j-q_j y lies between -eta and 1+eta for eta=2^-43. At phase zero the tight and wider grids have the same upper level boundary, and the tight predecessor lies strictly above both wider predecessors. Thus s_j/q_j=s_2/Q there. At phase P, s_2=1 mod Q, and all three indices are precisely one above their respective common level boundary.

For m=1,2 set E_m=s_2-m floor(Ps_2/Q)-s_(2-m). Each step advances w by one; E_m increments by delta_(2-m), except on the close where it is unwrapped by adding m. E_m is cumulative slack starting at zero. Put A_m=m w/Q+(q_(2-m)/Q)R. Then
 A_m-1-eta <= E_m <= A_m+eta.
As E_m is integer, the r-th unit cannot have arrived if mw+q_(2-m)<rQ, and must have arrived if mw>rQ. The unit integer margin dominates Q eta*(1+q_(2-m)/Q)<1. This gives the displayed windows, refining the first endpoint because E_2=0 at w=P.

For ordering: if E_1=1 at an interior phase then w>=P+1 and R >= (Q-w-Q eta)/q_1. Therefore
 A_2 >= 1+(2-q_0/q_1)(w-P)/Q-(q_0/q_1)eta > 1+eta,
so E_2>=1. Conversely if E_2=2 at an interior phase then R >= [2(Q-w)-Q eta]/q_0, so
 A_1 >= 1+(2q_1/q_0-1)(Q-w)/Q-(q_1/q_0)eta > 1+eta,
and E_1>=1. Endpoints are already known.

## Exact coincidence seams

For a positive slack in row j, use the predecessor cut a_j=s_j(x)-1, whose destination index is a_j+q_j e-h_j. Denote the actual cut by C_j(a_j) and ideal cut by 4D*3^(a_j/q_j). Then
 C_j(a_j)<X,  3^e(X+1)/2 <= C_j(a_j+q_j e-h_j).
Write eps_j=log 2-(h_j/q_j)log 3 and u=2^-85. Ignoring the positive 1 only weakens this to
 a_j/q_j-u < y <= a_j/q_j+eps_j/log 3+u.
If both row 0 and row 1 have positive slack, the named determinant d=q_0 a_1-q_1 a_0 therefore satisfies
 -q_0 q_1(eps_1/log 3+2u) < d < q_0 q_1(eps_0/log 3+2u).
The bounds are inside (-0.171,1.171), so d=0 or 1. The determinant q_0 h_1-q_1 h_0=1 yields exactly two cases.

* d=0: a_j=ell q_j. These are literally the same actual cut C=4D*3^ell. The common state is above this level boundary and within eps_1/log 3+u of it, well inside the first tight cell. Thus w=P before the step, P+1 on arrival.
* d=1: a_j=ell q_j+h_j. Their destination predecessor cuts are exactly the same level boundary 4D*3^(ell+e). The arriving state lies below that boundary but above the preceding tight cut, because its lower logarithmic bound differs from the boundary by at most eps_1/log 3+u, much less than 1/Q. Hence arriving tight phase is zero, the closing step Q.

These are necessary conditions for *any* simultaneous coarse/medium slippage on a state staying above the floor (with phase advancement imposed only for the shortest cycle). Both lower-cut indices are nonnegative since X>4D.

## Integer height fence

In the d=0 case, the source common cut 4D*3^ell is divisible by 4. Thus X is at least 4D*3^ell+1. The medium-grid inequality forces
 2 <= 4D*3^ell(exp(eps_1)-1) + 2*3^ell/8192,
using Euler's <2^39/W=1/8192 cut error and a deliberately loose bound on the scaled destination error. But eps_1<5.524e-25 and exp(eps_1)-1<5.525e-25. At ell<=5 the right is <1.328. Therefore ell>=6.

In the d=1 case, the common destination cut implies X+1<=8D*3^ell, hence X<=8D*3^ell-3 since X=1 mod 4. The medium source predecessor cut exceeds 8D*3^ell exp(-eps_1)-3^ell/8192. Consequently
 3 < 8D*3^ell(1-exp(-eps_1)) + 3^ell/8192.
At ell<=5 the right is <2.566, also impossible. Thus ell>=6. Both bounds use the residue 4x+1, not a rational replacement.

All numeric fences above can be checked from the manuscript's atanh log bounds and integer products. In particular q_0 q_1 eps_0/log 3 is between 1.1546 and 1.1548, the analogous row-1 quantity is between .1546 and .1548, and 2u q_0 q_1<.01591. The ordering estimates use Q eta<.297, q_0/q_1<.155, and q_1/q_0<6.477.

## Reusable archive connections

* [Collatz-27 inverse clock versus Paley](https://github.com/eliottcassidy2000/math/commit/a579ec3cc517e62d9434e9a25160ad2f9de0dbdf): preserving the integral read rather than just the abstract phase permutation is essential; here the modular residue 1 mod 4 raises the lower-height cutoff.
* [Ferrers compatible endpoint optima](https://github.com/eliottcassidy2000/math/commit/f8f841dd1bcf8b4364ac8fafc0e9783de6f53a69): independently feasible endpoints need a common compatible marked boundary; the determinant d picks precisely the two common seams.
* [BSD named-sector double coset](https://github.com/eliottcassidy2000/math/blob/7efcf390dce1c05fd2a20c87e8178b2878dba898/research/gauss-bsd-rationality-named-sector-double-coset.md) and [two named Frobenius classes](https://github.com/eliottcassidy2000/abstract-structures/blob/968996ec23e1b193acd1c2e53d9f91dff658348c/abstract-concepts/bsd-nonabelian-symmetric-two-frobenius-lane-test.md): paired scalar reports must retain the same witness. Those are method analogies, not transfers of a proof of rationality or Collatz.

The noncoincident case remains a genuine two-window search, with the medium slip between the two coarse ones. This narrows the simultaneous case from hundreds of billions of possible phases to two explicit seams and removes all six original low levels there. It does not exclude the shortest cycle or positive divergence.
