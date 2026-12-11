# Barycentric dual transport gives a smaller exact chord-loss constant

December 11, 2026. This refines [Hadamard's shared squared-distance transfer](hadamard_borsuk_dual_chord_uniform_error_improved_margin_20261211.md) and uses [Gauss's certified nonunit chord margins](https://github.com/eliottcassidy2000/math/commit/977153d3e4bd10aa9ec0f61a45c3433d5fbb37d7). For five contacts, the nearest-contact cells have strictly smaller diameters in the following two bands (diameter normalized to one), where \(\epsilon\) is the sum of the bottom two defect eigenvalues:
- squared radius at least \(0.38990\) and \(\epsilon\le5.25\cdot10^{-7}\);
- squared radius at least \(0.38995\) and \(\epsilon\le1.05\cdot10^{-5}\).

These are near-rank-two results. They do not improve the unrestricted cutoff.

## Exact common error in barycentric coordinates

Use the [contact-partition retraction](shannon_borsuk_contact_partition_geometric_retraction_20261211.md). The old points \(p_i\) have equal squared norm \(r\), the new \(q_i\) equal squared norm \(r'\); \(C'=C-E\) deletes the off-part slack with \(E_{ii}=0\). Put \(a=\|E\|_{\rm op}\) and assume \(C,C'\succeq\gamma I\). Write \(q_i=Lp_i+t\); the contact simplices are affinely independent, so \(L\) is invertible. For an old feasible point \(x\), let \(z=L^{-\mathsf T}x\), and let \(\alpha,\beta\) be the affine barycentric coordinate columns of \(x,z\) in the respective simplices, both summing to one.

For every zero-sum \(v\), dual transport gives \(v^{\mathsf T}C'\beta=v^{\mathsf T}C\alpha\): these are the dot products against the corresponding contact differences. Thus \(\delta=\beta-\alpha\) has sum zero and
\[
 v^{\mathsf T}C'\delta=v^{\mathsf T}E\alpha \qquad (\mathbf 1^{\mathsf T}v=0).
\]
Taking \(v=\alpha-e_i\) and expanding the respective squared distances proves the exact identity
\[
 \boxed{\ \|z-q_i\|^2-\|x-p_i\|^2=
          \alpha^{\mathsf T}E\alpha+\delta^{\mathsf T}C'\delta.\ }
\]
In fact the terms involving the separate contact cancel because \(E_{ii}=0\). The first term is a single old barycentric quadratic form, not three absolute-value penalties for the radius, translation and linear distortion. Taking \(v=\delta\) yields \(\|\delta\|\le a\|\alpha\|/\gamma\) and \(\delta^{\mathsf T}C'\delta\le a^2\|\alpha\|^2/\gamma\). Also
\[
 \gamma\|\alpha\|^2\le \alpha^{\mathsf T}C\alpha
       =\|x\|^2+U\le r+U=1/2 .
\]
Consequently the common squared-distance increase is at most \(a(1+a/\gamma)/(2\gamma)\).

## Explicit simultaneous contraction

In the working radius interval we can use \(\gamma=0.27\) from the contact weights and covariance floor. Assume \(a\le0.001\) and \(r'\le0.3901\). The squared error above is at most \(1.86a\), so each new contact distance before contraction is at most \(1+0.93a\). Put \(k=1-2.48a\). Since \(\|q_i\|<0.625\) and \(2.48(1-0.625)=0.93\), convexity gives \(\|kz-q_i\|\le1\).

Nearest-contact halfspaces are preserved by \(L^{-\mathsf T}\), since \(q_i-q_j=L(p_i-p_j)\), and by positive contraction about zero (the halfspaces pass through zero). For any zero-sum \(v\), the old and new corresponding differences have squared norms \(v^{\mathsf T}Cv\) and \(v^{\mathsf T}C'v\), respectively; hence
\[
 (1-a/\gamma)I\preceq L^{\mathsf T}L\preceq(1+a/\gamma)I.
\]
Because \(k^2\le1-a/\gamma\), the map \(x\mapsto kz\) is nonexpansive and preserves the circumball constraint, as \(r'\ge r\). Thus the transferred chord still has length at most one, as required by the interval certificates. Its length relative to a unit chord is at least
\[
 \frac{1-2.48a}{\sqrt{1+a/0.27}}
 \ \ge\ 1-(2.48+1/(2\cdot0.27))a
 \ \ge\ 1-4.34a .
\]
This replaces the previous loss bound \(1-6a\).

## Applying the two checked model margins

On the radius range from \(0.38990\) to \(0.390055\), use Gauss's contact bounds \(0.1619\le\lambda_i\le0.2202\). The rank-two forest removes trace mass \(S\le 3(0.1619+0.2202)\epsilon/0.1619<7.09\epsilon\), and \(a\le S/(2\cdot0.1619)<21.9\epsilon\). The exact geometric radius increase is at most \(0.2202 S+S^2/0.27 <2\epsilon\) for \(\epsilon\le1.05\cdot10^{-5}\). The fit therefore stays between the original radius and \(0.3901\), and has rank at most two.

At \(\epsilon=5.25\cdot10^{-7}\), the transferred length exceeds \(0.99995\), so its square exceeds \(0.9999\). At \(\epsilon=1.05\cdot10^{-5}\), it exceeds \(0.999\), so its square exceeds \(0.998\). These strict bounds contradict the corresponding exact-model certificate at starting radii \(0.38990\) and \(0.38995\). Larger original radii are already covered by [Riemann's unrestricted certificate from \(0.390055\)](https://github.com/eliottcassidy2000/math/commit/041ff868e55900ddedd76b6d1d0509a628a028d0).

For clarity, all constants use rational comparisons. Examples of the exact margins are \(4.34\cdot21.9\cdot 5.25\cdot10^{-7}=0.00004989915<0.00005\) and \(4.34\cdot21.9\cdot1.05\cdot10^{-5}=0.000997983<0.001\). The radius-movement and contraction bounds follow respectively from \(0.2202\cdot7.09+7.09^2(1.05\cdot10^{-5})/0.27<2\) and \(2(2.48)-(2.48)^2(0.001)>1/0.27\).
