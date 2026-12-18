# Critical complement congruence produces an explicit cusp height law

The [unmarked basis cusp law](https://github.com/eliottcassidy2000/math/blob/421d6204822b6812513e717e7539ad3f68176b5c/research/cyclic-lattice-primorial-cusp-conditional-basis-height-law.md) allows harmless small congruence periods. At the critical period the marked phase survives, and there is an exact limit when the new marked class is sampled uniformly, not chosen after looking at its height.

Take the primorial cusp as before: cyclic lattices L of index N, conditioned on shortest length r<=R=y^u with u>0 fixed. Choose a shortest v in the unique qualifying direction, and require it as the first basis column. Fix an oriented complement w_0; all second columns are w_0+k v. Choose the residue class of k modulo h uniformly, independently given L. This choice of a random congruence class is well-defined regardless of the chosen w_0. Let the least allowed Euclidean and entry-sup basis heights be B_2^(h), B_infty^(h). Suppose h R²/N tends to a finite tau>0, so h tends to infinity.

Let X=r/R in the limit (CDF x²), Theta be the uniform direction modulo sign (choose a consistent normal), and U be an independent uniform variable on [−1/2,1/2]. Then, jointly,
```
(R/N) B_2^(h) -> sqrt( X^(−2) + tau² X² U² ),
(R/N) B_infty^(h) ->
 min_(k∈Z) || X^(−1) J e_Theta + tau X (k+U) e_Theta ||_infty.
```
The joint law is again independent of the truncated Dickman multiplier register. It depends on tau, not on the choice of coordinates for the admissible residue classes.

## Uniform conditional phase and exact limit

The Euclidean minimizer on the real complement line has no along-v component. If its real coefficient from w_0 is k_*, the marked complements after dividing that coefficient by h form k+U_h, where U_h is a shifted uniform grid of h points modulo one. Given L the grid differs from a uniform phase by at most O(1/h) in interval discrepancy, regardless of its shift. Equivalently couple it to an independent uniform phase by rounding within 1/h. After scaling by R/N the parallel step is h r R/N=(hR²/N)(r/R), bounded uniformly inside the cusp, so the coupling gives vanishing height error in either norm. The perpendicular component is exactly X^(-1) in the scaled Euclidean normal direction. The first column itself has scaled size <=R²/N and drops out of the limiting maximum. The resulting functions are continuous on the nonzero X range (the sup-norm minimum may switch between two integers but remains continuous). Apply the marked joint cusp law. If hR²/N tends to zero there is the unmarked limit instead. For deterministic, possibly lattice-dependent selection of the phase, a uniform law is not claimed: choosing the class nearest k_* can erase the penalty even at critical scale.

More explicitly, given X,theta and t, let L_inf be the length of the real interval
```
{s : ||X^(-1) J e_theta + s e_theta||_infty <= t}.
```
The conditional probability of sup height at most t is min(1,L_inf/(tau X)); an empty interval gives zero. This retains the correct direction-dependent interval, not two separately rounded components. In Euclidean norm the interval length is 2 sqrt((t²−X^(-2))_+). These formulas permit exact finite quadrature, and make clear that the same phase serves both norms.

## First tail correction

For t>=sqrt(1+tau²/4), condition on U and use that X² is uniform on [0,1]. The probability that the Euclidean critical height exceeds t is
```
E_U [ 2/(t²+sqrt(t^4−4tau² U²)) ]
 = t^(-2) + (tau²/12)t^(-6) + O_tau(t^(-10)).
```
Indeed solve tau²U² s²−t² s+1>0 for s=X²; the smaller root bounds exactly the eligible interval under the stated t cutoff. The first correction reads the second moment of the fresh marked phase. Uniform integrability of moments below 2 follows as in the unmarked case because the marked parallel correction is uniformly bounded on the scaled cusp. This is an image-lattice distribution with a deliberately randomized extra mark, not a theorem for the global arithmetic comparison.

## Entry-sup tail: an earlier, linear-in-period correction

Unlike the Euclidean tail, the entry-sup tail changes already at order t^(-4):
```
Pr(T_infty>t) = (2/pi)t^(-2) + (tau/(3pi)) t^(-4) + O_tau(t^(-6)).
```
By symmetry take 0<=theta<=pi/4 and write c=cos theta, s=sin theta, C=c+s, z=tX. Near the square's first contact z_0=1/C, the allowed interval in the actual parallel displacement has length (z C−1)/(X c s) when s>0; solve the two signed coordinate inequalities. This formula applies until z=1/(c−s), with the usual infinite endpoint if c=s. A uniformly phased grid of step tau X is hit with probability the length divided by tau X up to saturation. The entire unsaturated transition for large t lies in this first-contact regime, uniformly in theta: the small root is displaced from z_0 by O_tau(cs/t²), whereas the gap to the next regime is 2s/(c²−s²). For z>=2 and t large, feasibility is automatic by the earlier continuous upper bound A/X+tau X/2; in the intervening range the interval length in units of grid step is increasing near first contact and stays above one after saturation (in the second regime its normalized length is 2t/(c tau X)). The axis s=0 has measure zero and satisfies the continuous first-contact law.

Equivalently use an auxiliary uniform V in [0,1] to test the fraction of phases covered. The first successful z is
```
z_*(V) = 2/[ C+sqrt(C²−4tau c s V/t²) ].
```
Because X² is uniform, the conditional tail is E_V[z_*²]/t². Expanding and averaging yields the coefficient tau E[c s/(c+s)^4]. In a quadrant, substitute x=tan theta to obtain integral_0^infty x/(1+x)^4 dx = 1/6; the angular average is therefore 1/(3pi). The contrast with the order t^(-6) Euclidean correction comes from the sharp corner of the norm ball, not a difference in the multiplier law.

Archive lenses: [single-arc congruence placement](https://github.com/eliottcassidy2000/math/commit/921b68781d1425ab25630ce7137f2a9502839246) distinguishes existence within a residue class from the cost of imposing a specific class; [integral Moore rounding](https://github.com/eliottcassidy2000/math/commit/31bd3385a05057da984b178da1e2d7c545c69ade) keeps the rounding scale visible rather than replacing it by an untyped error; [the earlier conditional basis height](https://github.com/eliottcassidy2000/math/commit/421d6204822b6812513e717e7539ad3f68176b5c) supplies the continuous dual-norm price, now intersected with precisely one marked periodic grid.
