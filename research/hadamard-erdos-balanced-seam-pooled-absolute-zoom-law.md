# A common absolute zoom gives a sharp logarithmic mass factor

[Hardy's comparison](https://github.com/eliottcassidy2000/math/blob/7264f721f337122b78ec2d434fcb1d715a1cda66/research/hardy-omission-balanced-seams-exact-weighted-depth-law.md) distinguishes common extra zoom from common absolute zoom. The latter has an exact leading coefficient and a second profile. In the four-label omission digit law, take all noninteger positive balanced seams of minimal depth at most h−2. Put a radius 2^(-h) window on each; the windows are pairwise disjoint, because the centers are on the depth-(h−2) grid. Reflect both sides and rescale distance by 2^h. If Λ_h is the resulting finite measure, then with r=2/3,

```
(4/3)^h Λ_h = (91/4374)(13h−87) F + (13/81) G + O(h r^h)
```

in total variation. In particular the mass is asymptotic to (1183/4374) h (3/4)^h, and the conditional shape has G mixture weight 54/(91h)+O(h^(-2)). Unlike the [Lebesgue tube law](https://github.com/eliottcassidy2000/math/blob/15e00597e1d1791d4ff6f0878eb634f33d12c6c9/research/weil-erdos-balanced-seam-double-accumulation-tube-law.md), this sums full reference digit-law mass in a depth-matched, disjoint window bank.

Proof. From the [exact two-profile zoom](https://github.com/eliottcassidy2000/math/blob/c2552af547cebac480b055e5250694243b73d0bb/research/hadamard-erdos-balanced-seam-common-zoom-and-mass-spectrum.md), the coefficient sum at fixed minimal depth m is S_4=1/27, S_m=13/162−r^(m−4)/27−r^(m−5)/162 for m≥5, and zero below 4. The two coefficients of the rescaled pooled law are (91/27) Σ_(m≤h−2) S_m and (3/2) Σ_(m≤h−2) S_m r^(h−m), respectively. The first sum is (13h−87)/162 + O(r^h); the second is (13/162)r²/(1−r)+O(h r^h). The factor h in the error simply comes from convolving two geometric tails with the same ratio. The normalized second coefficient follows by dividing by the total mass. No approximation is used in the coefficient sums.

One can also mark the depth of the selected window: on choosing a window by actual mass, the minimal depth divided by h tends to uniform on [0,1]. Conditional on selecting the G component instead, the *extra* depth h−m tends to 2+Geom(1/3), with the geometric variable supported on 0,1,… . For the first claim the rescaled F weights per depth tend to the same positive constant and the G sum is bounded. For the second they are weighted by r^(h−m), and the fixed-distance weights converge with a geometric dominating sequence.

Scope: the shared omission reference law only, not either unrestricted Erdős problem.
