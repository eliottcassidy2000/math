# A phase-occupancy harmonic height fence for every Farey Collatz cycle

This combines [Kaczynski's exact phase circulation](https://github.com/eliottcassidy2000/math/blob/604c11b73d28112807ad6ab3aef3de6d306fcb3d/research/collatz-rotating-cut-farey-phase-slip-occupancy.md), [Euler's uniform guard](https://github.com/eliottcassidy2000/math/blob/9b2a716827881d2605fb3cdad8f284a79654b9d7/research/euler-collatz-rotating-cut-uniform-guard.md), and [Levchenko's manuscript](https://github.com/pml777/collatz-cycle-bound/blob/main/paper/grid_bound.tex). The new budget constrains both coincident and noncoincident slips; no new cut scan is needed. All assertions about positive cycles assume the manuscript's finite certificates.

Use row 2, Q=2605281674813, h=1643749725074, P=1193652440098, H=753110839881, QH-hP=1. Let a cycle have (t,k)=u(Q,h)+v(P,H) with u>=1,v>=0. Write X_i=4x_i+1, m=min_i x_i, X*=4m+1, eps=log 2-(k/t)log 3>0. Then
[
 (4m+1)\,\epsilon < 0.60682615109.
]
The classical bound in the same X-coordinate is (4m+1)eps<1. The new constant is 2/(3 log 3) plus a rigorously bounded numerical discretization error. It applies to every cycle in the cone, not just the no-slack case.

For the first three candidate lengths, u=1,v=0,1,2, the new necessary minimum bounds are respectively
    m < 5.982e23, 1.064e24, 1.792e24.
The previous product-only bound in X was 9.858e23, 1.754e24, 2.953e24. In particular both of the first two candidates must hit source level <=5 (D=2^71, D*3^6=1.7213e24), whereas the old X-bound allowed the second to remain entirely in level 6.

## Proof

Let s be the actual tight cut index and s* the index of the minimum. By Euler's error bound, with y_i=log_3(X_i/(4D)) and eta=2^-43 we have
    -eta <= s_i-Qy_i <= 1+eta.
Monotonicity gives s_i>=s*. Decompose the difference uniquely as s_i-s*=r_i+Q L_i, 0<=r_i<Q, L_i>=0. Comparing y_i and y* yields
    X*/X_i <= 3^((1+2eta)/Q) * 3^(-r_i/Q) * 3^(-L_i).
The X-coordinate identity gives eps=sum_i log(1+1/X_i)/t. Thus
[
 X_*\epsilon < K\,\frac1t\sum_i 3^{-r_i/Q-L_i},\qquad K=3^{(1+2\eta)/Q}.
]
Drop the integer height lift L_i only for the coarse upper bound.

The phase circulation says the multiset of w_i=P s_i mod Q is u full Q-circles plus v blocks of P consecutive phase points, with multiplicity. In geometric order r_i/Q, a full circle is the uniform grid. Each P-block, though apparently nonuniform in geometric order, is nearly uniform: because P^(-1)=-h mod Q and h/Q=H/P−1/(PQ), as j ranges from 0 to P−1 its points are rotations of the P-point mesh perturbed circularly by j/(PQ)<1/Q. The mesh property uses gcd(H,P)=1. This retains the named arc rather than replacing excess visits by arbitrary locations.

For f(z)=3^-z, z∈[0,1), its integral I=2/(3 log 3). A full Q-grid satisfies sum f <= Q I+2/3 by a monotone Riemann sum. A perturbed, rotated P-grid has at most Pa+2 points in [0,a] for every 0<=a<1: enlarge the arc at both ends by 1/Q, use the uniform mesh count <=P(a+2/Q)+1, and 2P/Q<1. Layer cake (or integration by parts) gives sum f <=P I+4/3. Consequently the right-hand average before K is at most
    I+ [(2/3)u+(4/3)v]/t
    <= I + 4/(3P).
Including K gives less than 0.60682615109. Thus the old single maximum has been replaced by a phase-averaged maximum. The proof does not assume independence of the arcs or anything about their marked locations.

## The integer lift count at the upper end of the shortest candidate

The stronger inequality retaining L_i becomes useful at the shortest candidate, where the r_i are exactly 0,...,Q−1. Let f be the fraction of states with L_i>=1. Among all such choices the loss
    sum_i 3^(-r_i/Q)(1-3^(-L_i))/Q
is minimized by placing those fQ states on the largest r values and choosing L=1. Therefore the loss is at least
[
 \frac23\int_{1-f}^{1}3^{-z}\,dz
 = \frac{2}{9\log3}(3^f-1).
]
(The left Riemann sum dominates the integral.) It follows that
[
 3^f-1 < \frac{9\log3}{2}\bigl(I+2/(3Q)-X_*\epsilon/K\bigr).
]
If the shortest candidate's minimum is in source level 5 or above, m>=D*3^5−1 (allow the cut boundary rounding), the displayed quantity yields f<0.10515. Thus **over 89.485 percent** of all the states are in their minimum possible full-index lift, as measured from their own minimum index, not merely in a small geometric band.

In no-slack motion r_(i+1)=r_i-h mod Q. Set b_i=1[r_i<h]. Then L_(i+1)-L_i=e_i-b_i, with e_i actual parity. A departure from the balanced mechanical word is exactly a nonzero jump of this marked nonnegative lift. The bound above therefore controls the number of possible lift excursions near the upper endpoint: at most 2 f Q parity changes from the balanced word, since each transition touching a positive lift can be charged to an adjacent lifted state. This is a constraint on the full height/parity path, including noncoincident slips; it does not imply there are too few departures for an integer cycle. To go further, combine with the [near-repeat affine patch fence](https://github.com/eliottcassidy2000/math/blob/615b9a7b23f53ccd890024366ecce813c2343a53/research/collatz-near-repeat-parity-patch-denominator-fence.md), which tests actual integrality, not just this occupancy.

## Numerical checks

Use the manuscript's 100-term logarithm bounds, or Euler's fixed-point bounds. For the first three candidates eps is respectively within the intervals (2.53612,2.53614)e-25, (1.42611,1.42613)e-25, (8.46877,8.46880)e-26. The rounded bounds above follow immediately. The factor K is <1+5e-13; disk-retaining error 4/(3P)<1.118e-12, giving the stated constant. For the shortest candidate at the level-5 floor, I−4D*3^5 eps is approximately .0247667; the exact log inequality gives f<.10515.

Three archived mechanisms: [Ferrers partial fibre](https://github.com/eliottcassidy2000/math/blob/8bf0f8ca6584fd4770a244df77540e4bc8d550f1/research/ferrers-rule90-global-single-partial-fibre.md) records named excess intervals; [prime-ending flow](https://github.com/eliottcassidy2000/math/commit/92d624919e7cc19415c07463eef89804c64b764e) gives the circulation behind the phase count; [named-sector BSD mass](https://github.com/eliottcassidy2000/math/blob/7efcf390dce1c05fd2a20c87e8178b2878dba898/research/gauss-bsd-rationality-named-sector-double-coset.md) shows why a uniform scalar average needs a same-witness mass certificate. Here the Farey determinant supplies that uniform mesh certificate explicitly. The integer lifts are the remaining information.
