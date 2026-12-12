# The three-slack branch has a rational parametrization at every threshold

[Fermat's support theorem](https://github.com/eliottcassidy2000/math/commit/e4362c94028fa3d2d32b3473d96bf876b77bb142) gives three consecutive slacks to second order, and [Hardy's local quartics](https://github.com/eliottcassidy2000/math/commit/f1bdd8369c3beb26f75b91bd54c0f37dc3160841) pin that face near balance for every fixed odd \(m\). The branch never breaks down inside this face: it has an explicit, monotone rational parameter at every positive threshold. For \(m\ge7\) this gives a global lower envelope for the full problem, not a claim that another active pattern cannot win.

Let \(h=(m-3)/2\). Require \(x_i x_{i+1}\ge b\) and prescribe that the \(m-3\) edges complementary to three consecutive ones have capacity exactly \(b\). For \(0<b\le1/m^2\) there is a unique \(q\in(0,1]\) with
\[
 u=\frac{q}{q^2+(m-5)q+4},\quad
 r=\frac{h-1+q}{h},\quad
 b=r u^2 .
\]
The exact maximum missing capacity on this face, i.e. the sum of all capacities minus \(mb\), is
\[
 2uw+w^2-3b,\qquad w=(2/q-1)u.
\]
The binding chain alternates \(u,v\) with \(v=ru\); the two middle fibers are \(w,w\). This profile gives a feasible asymptotic missing-edge lower bound in simple graphs by the prior [uniform-cut realization](./heraclitus_erdos23_pentagon_missing_edge_second_order_sharp_20261212.md), with threshold slack first. It is the exact full envelope near balance by Hardy, and at every threshold for \(m=5\) by the [smallest-fiber argument](./heraclitus_erdos23_pentagon_global_missing_edge_envelope_20261212.md).

**Global proof on the face.** The binding chain has \(h+1\) copies of \(u\), \(h\) copies of \(v=b/u\), with both endpoints \(u\). At fixed \(u\), replace the two inner fibers by their mean \(w=(1-(h+1)u-hb/u)/2\). This increases their product, preserves their total contribution to the outer edges, and keeps all capacities feasible. Indeed before averaging each is at least \(b/u\), and their product is at least \(b\). The feasible interval for \(u\) is exactly \(w(u)\ge\max(\sqrt b,b/u)\), a convex interval since \(w\) is concave and the right side convex. Set \(q(u)=hb/u^2-h+1\). The derivative of \(2u w+w^2=(u+w)^2-u^2\) is
\[
 (u+w)q(u)-2u .
\]
For \(u\le\sqrt b\), \(q(u)\ge1\) and feasibility gives \(w\ge b/u\ge u\), so it is nonnegative. If \(u>\sqrt b\) and \(q(u)\le0\), it is negative. In the remaining range \(0<q(u)<1\) the derivative is
\[
 \frac{q(u)}2\left[1-u\left(m-5+q(u)+4/q(u)\right)\right].
\]
At fixed \(b\), \(q(u)\) is decreasing. The function \(q/(q^2+(m-5)q+4)\) is strictly increasing for \(0\le q\le1\), since its derivative has numerator \(4-q^2\). Therefore there is at most one stationary point there, and it is the maximum. The proposed parametrization gives it: \(b(q)=r(q)u(q)^2\) is strictly increasing onto \((0,1/m^2]\), \(w\ge u\ge v\), and \(uv=b\), so the other three capacities are feasible. At the endpoint \(q=1\) all fractions are balanced. This also proves uniqueness on the prescribed face, apart from its placement around the cycle.

**A degree drop and low-threshold behavior.** Eliminating the parameter gives
\[
 ((h-1)^2-4)u^4-(h-1)u^3+hbu-h^2b^2=0.
\]
At \(m=9\) this is actually cubic, \(-2u^3+3bu-9b^2=0\). For each fixed \(m\ge7\), as \(b\downarrow0\) the branch's missing-edge fraction is
\[
 \tfrac14-\sqrt{h(h-1)}\,\sqrt b+O_m(b).
\]
Indeed \(r\to(h-1)/h\), \(u\sim\sqrt{hb/(h-1)}\), and \(u+w=(1-(h-1)u-hv)/2\). In contrast at \(m=5\) we have \(r=q\to0\), and the global deficit from \(1/4\) is \((3/2^{4/3})b^{2/3}+O(b)\).

The replay validates the rational parametrization, edge constraints, and polynomial relation at 3,136 parameter/length pairs.

```js
let cases=0;for(let m=5;m<=101;m+=2)for(let j=1;j<=64;j++){
 const h=(m-3)/2,q=j/64,r=(h-1+q)/h,u=q/(q*q+(m-5)*q+4),v=r*u,b=u*v,w=(2/q-1)*u;
 const x=[u,w,w,u];for(let i=4;i<m;i++)x.push(i%2?u:v);
 const edges=x.map((y,i)=>y*x[(i+1)%m]);
 if(Math.abs(x.reduce((a,x)=>a+x,0)-1)>1e-12||
  Math.abs(Math.min(...edges)-b)>1e-12||
  Math.abs(edges.reduce((a,x)=>a+x,0)-m*b-(2*u*w+w*w-3*b))>1e-12||
  Math.abs(((h-1)**2-4)*u**4-(h-1)*u**3+h*b*u-h*h*b*b)>1e-13)throw Error({m,q,x});
 cases++;
}
console.log({cases});
```
