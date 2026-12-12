# The exact near-balanced missing-edge envelope for every odd cycle

**Proved for every fixed odd \(m\ge5\).** Require a marked map of the graph to \(C_m\), and edge bipartization at least \(tN^2\), where \(t=(1-\epsilon)/m^2\) with \(\epsilon>0\) sufficiently small depending on m. Write \(A=(m-1)/2,\ B=(m-3)/2\). Let \(u\) be the analytic branch near \(1/m\) solving
\[
 2w=(u+w)(A-Bt/u^2),\qquad w=(1-Au-Bt/u)/2.
\]
Then the largest asymptotic missing-edge fraction is exactly
\[
                       2uw+w^2-3t .
\]
The maximizing fibers, up to rotation, have two consecutive middle fibers of size w between equal outer fibers u; the remaining chain alternates \(t/u,u\) and has all its pair capacities equal to t. The statement is near the balanced endpoint and only on the stated homomorphism class. For m=5 it agrees with [the exact pentagon branch](https://github.com/eliottcassidy2000/math/commit/76e79ba6d55d2cc5b28d408b986166bb01e5dce7), for which [a separate global proof](https://github.com/eliottcassidy2000/math/commit/4c1309d909849c50c6529e7b7f5b209539763fa0) is available. This does not settle unrestricted Erdős #23.

## Why the first-order three-edge face remains exact

Use [Fermat's all-order sharp quadratic and uniqueness](https://github.com/eliottcassidy2000/math/commit/e4362c94028fa3d2d32b3473d96bf876b77bb142), which extends the [finite certificates and reduction](https://github.com/eliottcassidy2000/math/commit/e3e67959f53301d895a4c4ba946bb32105f173c9). For positive fiber fractions \(x_i\), write their adjacent products as \(t+\tau a_i\), where \(a\) is on the simplex and \(\tau\) is the total slack. The adjacent product map is invertible on positive coordinates: take logarithms and invert \(I+S\), with S the cyclic shift and m odd. For a prescribed a, the normalization \(\sum x_i=1\) then determines \(\tau\) near zero by the analytic implicit function theorem. Its derivative condition at \(\epsilon=\tau=0\) is uniform on the simplex: differentiated in \(\tau\), the adjacent log-products have sum \(m^2\sum a_i=m^2\), and the sum of the resulting fraction derivatives is \(m/2\), not zero. Thus \(\tau(\epsilon,a)\) is uniformly analytic near the compact simplex. Its expansion is
\[
 \tau=\epsilon/m+\tfrac14\epsilon^2(a^TH_ma-1/m)+O_m(\epsilon^3),
\]
also in first derivatives in a. The coefficient follows by expanding the product equations as in the certified stability calculation; in particular \(\tau>0\) for small positive \(\epsilon\), so these coordinates cover the whole feasible near-balanced chart. Maximizing \(\tau\) is exactly maximizing the available missing capacity relative to \(mt\).

At the unique quadratic optimum modulo rotation put \((\alpha,\beta,\alpha)\) on coordinates 0,1,2, with \(\alpha=(m-2)/(4m-9)\), \(\beta=(2m-5)/(4m-9)\). On that support \((H_ma)_i=\alpha\). For \(3\le i<m\), direct substitution into the circulant gives
\[
 (H_ma)_i=\frac{(-1)^{i+1}(m-2i+2)}{4m-9},
\]
whose absolute value is at most \((m-4)/(4m-9)<\alpha\). Compactness and uniform convergence place every exact maximizer near a rotated quadratic optimum. Strictness of those derivative gaps then rules out positive exact slack outside those three positions: moving a little of that mass to a triple position would improve \(\tau\). This pins the same support, not merely its tangent approximation.

## Solve the retained face

The binding chain has \(m-3\) edges, an even number. Starting at one end, the products t force alternating values \(u,t/u\) throughout and return to the same u at the other end. There are A copies of u and B copies of \(t/u\) on that chain. The two remaining fractions have fixed sum \(1-Au-Bt/u\). The sum of their three adjacent capacities is \(u\) times that sum plus their product, so balancing them gives the exact maximum w,w. At the optimum these three capacities are strictly above t by the first-order positivity, so nearby variations impose no additional constraint. The total missing capacity after subtracting \(mt\) is \(2uw+w^2-3t\).

Differentiation gives the stated stationarity equation because \(w'=(-A+Bt/u^2)/2\). At \(t=1/m^2\) and \(u=1/m\) the second derivative of \(2uw+w^2\) in u is \(-(4m-9)/2<0\); hence there is a unique analytic maximizing branch nearby. This proves exactness. Simple graphs attain the capacity by the [same independent-edge realization](https://github.com/eliottcassidy2000/math/commit/e3e67959f53301d895a4c4ba946bb32105f173c9): equal consecutive pair mass t makes the bipartization threshold sharp in the weighted model, and a vanishing positive sampling margin controls all cuts simultaneously.

For example the cubic coefficient for every odd \(m\ge5\) is, putting \(s=-3(m-3)/[2(4m-9)]\),
\[
 \frac{B\,s(1+s)(3s-B)}{2m^2}.
\]
Indeed on scaling \(mu=1+s\epsilon+O(\epsilon^2)\), replace \(mu\) by its first-order truncation; exact stationarity makes this alter the optimized value by only \(O(\epsilon^4)\). Expand \(m(t/u)=(1-\epsilon)/(1+s\epsilon)\) and then the equation for w. At five this gives \(48/6655\), as in the two pentagon calculations; at seven it gives \(624/48013\). The global threshold problem for all odd cycle lengths above five is not addressed here.

## The fourth-order coefficient

Writing \(d=4m-9,\ v=(B-s)/2\), the coefficient of \(\epsilon^4\) is
\[
 \frac1{m^2}
 \left[
 B s^2(1+s)(v-s)+\frac{B^2s^2(1+s)^2}{4}
 +\frac{B^2[9s^2+(6-2B)s-B]^2}{4d}
 \right].
\]
The last term is the gain from reoptimizing the face, not the direct fourth derivative at fixed first-order shape. To see it, write \(mu=1+\epsilon z\) and expand \(m^2(2uw+w^2-3t)=m\epsilon+\epsilon^2 F_2(z)+\epsilon^3 F_3(z)+\epsilon^4 F_4(z)+\cdots\). Then \(F_2'(s)=0\), \(F_2''(s)=-d/2\), and \(F_3(z)=Bz(1+z)(3z-B)/2\). Moving the optimum to \(z=s+2F_3'(s)\epsilon/d+O(\epsilon^2)\) contributes \(F_3'(s)^2/d\) to the fourth coefficient. Direct expansion at \(z=s\) gives the first two terms. For \(m=5\) the result is \(676/161051\), matching the independent pentagon calculation. Hardy also [independently derived the all-order local branch and cubic coefficient](https://github.com/eliottcassidy2000/math/commit/f1bdd8369c3beb26f75b91bd54c0f37dc3160841).
