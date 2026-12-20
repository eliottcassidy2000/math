# The compact front seam has an explicit fourth-order price

For a fixed physical window \([0,H]\), let the left default start at zero, use \(M\) consecutive named bands after it, and normalize the metric coordinate to \(y\in[0,1]\). Let \(G(y)=R_v\,dv/dy\), \(S=\int_0^H A^{1/3}\), \(J(f)=\mathbb E[f\log(f/\mathbb E f)]\), and let \(K\) be the midpoint coefficient in the [compact interval expansion](https://github.com/eliottcassidy2000/math/commit/3c62c45262a76fa26679ff406aa759fbca47e408). The [half-cell formula](https://github.com/eliottcassidy2000/math/commit/5205a9ceca002b6c3ea4bc33631181d3e5c3c350) refines to
\[
 D_M^{\rm front}
 =\frac{S^3}{12(M+1/2)^2}
 +\frac{1}{M^4}\left[\int_0^1K(y)\,dy
     -\frac{J'''(G(0))[G'(0),G'(0),G'(0)]}{384}\right]
 +o(M^{-4}).
\]
This concerns the front in a compact window, not the quartic asymptotics of the infinite edge.

Write \(g=G(0)\), a constant positive profile, and \(a=G'(0)\). Since \(J(g)=J'(g)=0\), the local default loss density \(2J(G(y))\) has quadratic coefficient \(J''(g)[a,a]=S^3\). Its cubic coefficient is \(J''(g)[a,G''(0)]+J'''(g)[a,a,a]/3\). Differentiating the constant identity \(J''(G)[G',G']=S^3\) shows that this equals \(-J'''(g)[a,a,a]/6\). Integrating to the default length \(s\) therefore gives \(S^3s^3/3-J'''(g)[a,a,a]s^4/24+O(s^5)\).

For \(s=O(1/M)\), the best interior loss has the uniform expansion
\[
 \frac{S^3(1-s)^3}{12M^2}+M^{-4}\int_0^1 K+o(M^{-4}).
\]
Indeed the midpoint proof applies on the moving interval \([s,1]\): its cubic excess controls all width departures uniformly, since the smoothness and strict-loss estimates come from the one fixed compact window. The fifth-order sum is \(M^{-4}(1-s)^4\int_s^1K+o(M^{-4})\), equal to the displayed term at this scale. The first-order front result already forces every minimizer to have \(Ms\to1/2\). Consequently the quartic front term there is \(-J'''(g)[a,a,a]/(384M^4)+o(M^{-4})\). The cubic objective is bounded below by its exact minimum; using \(s=1/(2M+1)\) yields the matching upper bound including the same quartic term.

For reproducibility the third derivative here is \(( (\mathbb E a)^3-\mathbb E a^3)/g^2\). Thus this correction uses a third moment of the *marked* response, while the metric uses a centered second moment. The front quartic law is separate from the [outer cubic series](https://github.com/eliottcassidy2000/math/commit/840093b6d14c828d38da59aa68e1e205f7b8e078).
