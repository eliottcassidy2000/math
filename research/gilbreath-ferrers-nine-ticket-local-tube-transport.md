# Local tube law: sharp transport to the Cantor measure despite global oscillation

[Euler's Fourier coefficients](https://github.com/eliottcassidy2000/math/blob/da633a8ab98f3724815c32f1ba2069ac78ec1464/research/euler-ferrers-nine-ticket-boundary-fourier.md) describe the oscillating **mass** of the boundary tube. Its normalized **location** has a unique limit: the equal-lobe uniform three-digit Cantor measure. In fact its transport error is exactly linear in tube width times a nonconstant logarithmically periodic profile.

Use the [two-lobe boundary](https://github.com/eliottcassidy2000/math/blob/7b8794b2cea682acb56e05d287aaab85cd398a9a/research/gilbreath-ferrers-nine-ticket-boundary-cantor-tube.md): the left lobe K is the separated Cantor set in [0,ell], ell=2/9, made from three copies of ratio 1/8 and left translations 0,H,2H with H=7/72 (translations here, not physical gap lengths). Write g=5/72 for the two primary complement gaps and nu for the equal-digit probability on K. The right lobe is 1-K. Let mu be equal mass on nu and its reflected measure. Let P_t be normalized Lebesgue measure on the full real-line tube of radius t/2 about the boundary. For 0<t<=g choose n with tau=8^n t in [g,8g] (either choice at an endpoint). Then
```
W_1(P_t,mu) = 8^-n W_1(Unif[-tau/2,ell+tau/2], nu).
```
Thus even though the unnormalized scalar tube has every Fourier harmonic, its probability law localizes at error Theta(t), uniformly in phase; a t^d error for d=log_8(3) would not be sharp.

Proof: at levels 0,...,n-1 the blown-up cylinder gaps are at least t, so the descendant tubes are disjoint except endpoints. They all have equal length. Inside each depth-n cylinder the scaled tube is one interval, as tau>=g and all complement gaps of K are at most g. The two large lobes also have disjoint tubes up to endpoints. Thus P_t and mu assign exactly the same weight 1/(2*3^n) to every ordered cylinder. In one dimension the optimal transport couples quantiles, so no cross-cylinder transfer is needed; the cost on each cylinder is the same affine copy of the displayed one-lobe cost. This proves the identity. The one-lobe cost is continuous and strictly positive on the compact phase interval (the left and right external slivers alone cost at least tau^2/[4(ell+tau)]), giving the uniform sharp rate.

## An explicit portion of the transport profile

For 4/9<=tau<=5/9 the uniform interval is larger in the following quantile sense: at u<=1/2 its quantile lies no higher than the Cantor quantile (and the reverse inequality holds at u>=1/2). To see this, expand u into ternary digits. If the first digit differing from 1 is a zero at position k starting at zero, then 1/2-u>=3^-k/6, whereas the absolute offset of the Cantor quantile from ell/2 is at most (ell/2)8^-k. The uniform quantile's offset is (ell+tau)(1/2-u), at least (ell/2)3^-k under the assumed phase inequality. Endpoints with two expansions do not affect the integral.

The mean absolute offset of the Cantor quantile from the lobe center is a=(2/3)H+a/24, by separating the two outer digits and the middle digit. Hence a=14/207. Integrating the ordered absolute offsets yields
```
W_1(P_t,mu)/t = 1/4 - 5/(414*tau),    4/9<=tau<=5/9.
```
In particular the global rate has an explicit, nonconstant phase dependence even after normalizing out the tube mass. On every phase the exact coefficient is the one-lobe quantile integral divided by tau. This concerns the synthetic spend boundary, not prime gaps.
