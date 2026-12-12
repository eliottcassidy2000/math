# Exact precision of the Cartier tower compatibility defect

The [two-depth rigidity theorem](https://github.com/eliottcassidy2000/math/commit/b102a00c5707f09a3cda5ea41eb72b62876a2ff4) says exact compatibility restores the affine reflection classes. There is a sharp finite-precision version. Let p>=5, take ordinary centers not in the same reflection orbit, and require an *exact* Cartier isometry at depth two. Its restriction to depth one differs from exact Cartier compatibility by a **scalar base unit**. The largest e for which the depth-one reads can still agree modulo the e-th power of the base parameter is
\[
 \begin{cases}
 1,&\text{one center is }-1/2,\\
 2,&\text{both centers have nonzero cubic jet.}
 \end{cases}
\]
The bound is over all exact depth-two Cartier isometries with arbitrary formal base change. For p=3 there is only one ordinary center, so no nonreflection case. Centers in the same reflection orbit have exact compatibility.

## An exact multiplier before truncation

Use the square-root parameters from the earlier proofs, and write t' -> f(t), alpha=f'(0), X=H_c in the source and H_{c'} in the other chart. For clarity define the two normalized unit ratios
\[
 D(t)=\frac{f(t)f'(t)}{\alpha^2t},\qquad
 Y(t)=\frac{f(t)H_{c'}(f(t))}{\alpha t H_c(t)} .
\]
In depth two the primitive generators, at variables u=t^p and t, are u² and t^(p(p−1)+2)H_c(t^p)^(p−1). Their derivative product transforms, after normalizing its constant ratio, by D(t)^(p+1) Y(t)^(p(p−1)). To see the coefficient-read factor, apply the one-step derivative transformation twice: the q=p² top normalization read has Jacobian f'^(1−q), so the total derivative product is tested with f'^(p+1), once per primitive stage with Frobenius on the first. The exact depth-two Cartier condition therefore gives
\[
                     D^{p+1}Y^{p(p-1)}=1.
\]
In particular D is a pth power (differentiate, or extract the unique unit (p+1)-st root). At depth one the coefficient-read change is controlled by D^(1−p). This is a scalar in F_p[[t^p]], not merely a multiplier in the normalization. If Y≠1, the first nonzero coefficient of its deviation has order ord_t(Y−1), so the scalar defect has exactly this order in the depth-one base parameter t^p: taking the pth power multiplies the t-order by p, while (p+1) and p−1 are units. The leading scalar alpha² has no effect after exponent p−1.

## The first two coefficients decide the optimum

Put S=1/c+1/(c+1), K=1/[c(c+1)], and use primes for c'. Inverting the normalized-log square-root parameter gives
\[
 H_c(t)=1+(S/3)t+(S^2/36+K/4)t^2+O(t^3);
\]
these follow directly from the cubic and quartic coefficients of the normalized logarithm. Since D is a pth power, its coefficients at t,t² vanish. The coefficients of t and t² in f f'/(alpha²t), written f=alpha(t+a_2t²+a_3t³+...), are 3a_2 and 4a_3+2a_2². Thus f=alpha t+O(t^4), using p>=5. Consequently
\[
 Y(t)\equiv H_{c'}(\alpha t)/H_c(t)\pmod{t^3}.
\]
Its first coefficient vanishes exactly when alpha S'=S. If just one center is the midpoint this is impossible. Otherwise it fixes a unique alpha, and the second coefficient vanishes exactly when alpha² K'=K. Together these two identities give K/S²=K'/S'^2, equivalent to (2c+1)²=(2c'+1)², hence to reflection. So for unrelated ordinary centers the first defect is forced at degree one or two as stated.

Every tangent alpha in F_p^* is attainable for an exact isometry at depth two: in the [fixed-depth unit recursion](https://github.com/eliottcassidy2000/math/commit/ddbdb8f62599260bd69572b136ab316d4146b6af) replace t phi(t^p) by alpha t phi(t^p), which only replaces H_{c'}'s argument by alpha v phi(v)^p. The scalar alpha powers disappear from the marked top product. Thus when both cubic jets are nonzero choose alpha=S/S', attaining degree two. This is finite compatibility precision of marked carry orders, not an all-prime gluing result.
