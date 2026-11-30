# What the fourth map has to contribute on a three-sheeted cover

Let \(C:w^2=D(t)\), \(D(t)=(t^4+1)(t^4-6t^2+1)(t^4+6t^2+1)\), and let \(E:y^2=x^3-36x\). For a rational cubic \(t=h(u)\) let \(X_h\) be the normalized curve \(w^2=D(h(u))\) and \(\pi:X_h\to C\) its degree-three projection. Use the rational vector space of maps of Jacobians to \(E\). Its symmetric pairing is \(\langle f,g\rangle=f g^\vee\), using canonical polarizations and \(\operatorname{End}_{\mathbb Q}(E)=\mathbb Z\); its diagonal is the degree of the induced curve map. Constants are removed by passage to Jacobians. A fourth compatible copy means a rational isogeny factor in addition to the three from \(C\).

**PROVED.** On the seed, take the two maps passing through \(v^2=P(s)\), \(s=t^2\), then through \((s^2,v),(s^{-2},v/s^3)\) to the common cubic and its rational 2-isogeny to \(E\). Their degrees are both eight. On the intermediate genus-two curve the involution \((s,v)\mapsto(-s,v)\) fixes the first map and negates the second, so their pairing vanishes. The remaining map
\[
             g_3(t,w)=(t^2+t^{-2}, w/t^3)
\]
has degree four: the quotient-line coordinate has degree four. The sign of \(t\) negates this map and fixes the first two. Thus the old maps \(g_i\) have Gram matrix \(\operatorname{diag}(8,8,4)\). They span the rational Hom space by the rank-three theorem. On \(X_h\) their Gram matrix becomes \(\operatorname{diag}(24,24,12)\) since trace after pullback is multiplication by three. [Seed maps and rank](../hopf_pullback_socket_metagraph_20261130/PULLBACK.md) · [Degeneracy pairing at level 88](../rational_branch_collision_20261130/LEVEL.md)

For a proposed global map \(f\) of degree \(d\), set \(b_i=\langle f,\pi^*g_i\rangle\). The exact test is
\[
       d-\frac{b_1^2}{24}-\frac{b_2^2}{24}-\frac{b_3^2}{12}>0 .
\]
This is its squared length after orthogonal projection off the three old maps. Equivalently it is \(d-\|\pi_* f\|^2/3\), with trace defined by summing the three conjugates in the elliptic group. In the full \(S_3\) closure the nontrivial component visible downstairs is the standard two-dimensional representation. If the base, quadratic discriminant, cubic and closure ranks are \(r_1,r_2,r_3,r_6\), then \(r_6=r_2+2(r_3-r_1)\). This follows by decomposing the rational section representation into its trivial, sign and standard parts. It allows a single rank gain on the nonnormal cubic.

A positive control over the same target uses the auxiliary seed twist by \(t\), of rank zero by the genus-zero Hom description. Under \(t=u^3-36u\) the new curve is \(E\) itself. The identity has degree one and its trace descends to a constant, giving squared residual one. This example uses a different seed. The [two-collision construction](TAILS.md) computes the residual for a fourth direction on a degeneration of the requested seed.

## The two possible genera and the obstruction to capturing four seed roots

**PROVED.** For *any* rational cubic change, \(g(X_h)\) is either 15 or 17. The preimage of the twelve seed roots has 36 odd points counted before ramification. Over one critical value in that set, each possible cubic ramification pattern, \((2,1)\) or \((3)\), removes exactly two from the number of branch points of the double cover. If there are \(k\) such values, \(g(X_h)=17-k\). A rational cubic has ramification budget four. The rational Galois orbits on the seed roots have sizes \(4,4,2,2\), so \(k=0,2,4\) are the only choices by counting.

For \(k=4\) all four values must have profile \((2,1)\). Their union would be the roots of one of \(t^4+1,t^4+6t^2+1,t^4-6t^2+1\). Pull back the double cover branched at exactly those four values along \(h\). The four simple preimages form its whole branch set upstairs, giving a second genus-one curve and an unramified map of degree three to the first. The induced rational 3-isogeny on their Jacobians, and its dual, yield a rational cyclic order-three subgroup of the target Jacobian. Each of the three even quartics has \(j=1728\); for \(t^4+ct^2+1\) the binary-quartic formula is \(16(c^2+12)^3/(c^2-4)^2\). On \(y^2=x^3+ax\) the 3-division polynomial is \(3x^4+6ax^2-a^2\). A rational cyclic subgroup of order three would have a rational \(x\)-coordinate, making \(x^2/a\) a rational root of \(3z^2+6z-1\), which has none. This excludes \(k=4\). Both remaining cases occur, for example \(h=u^3-3u\) and \(h=-1+(u^3-6u)/4\) respectively. In the latter case the two finite critical values are \(-1\pm\sqrt2\).

For any nonconstant map of a hyperelliptic curve to \(E\), translating geometrically sends the hyperelliptic involution to negation on the image. Its quotient-line map has the same degree \(d\), and the branch points of the source must occur with odd multiplicity among the four fibers over \(E[2]\). Hence \(4d\ge2g+2\). This constrains a proposed lift of a map from a reducible fiber.
