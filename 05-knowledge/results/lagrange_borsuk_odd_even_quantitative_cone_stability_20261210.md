# Explicit rotated-simplex radius gains in both parities

The [even-dimensional frame bound](https://github.com/eliottcassidy2000/math/commit/da3eb154) uses a balanced sign identity that does not transfer to odd dimensions. A different argument controls the **directions** directly: opposite perturbations along a shared ray force one of its two coefficients to be small. Trimming these overlaps first locates a balanced pair of faces; the transverse derivative then makes the trimmed mass linear, not square-root, in the angular defect. This gives an explicit improvement in odd dimensions and a further dimension factor in even dimensions, for the small-ball version of the Borsuk cover.

Let \(d\ge3,\ n=d+1,\ k=\lfloor d/2\rfloor,\ \ell=\lceil d/2\rceil\). Put
\[
 \gamma=\sqrt{\frac{k\ell}{(n-k)(n-\ell)}},\qquad
 R_0^2=\frac1{2(1+\gamma)},\qquad
 L=\begin{cases}\binom nk& k<\ell,\\[2pt]\frac12\binom nk&k=\ell.\end{cases}
\]
For \(0<\alpha\le1/10\) take
\[
 \boxed{\displaystyle \xi=\min\left\{10^{-22}n^{-16},
                              \frac{\alpha^2}{51200\, n^3 L^2}\right\}.}
\]
A diameter-at-most-one set in a ball of squared radius \(R_0^2+\xi\) has, with Haar probability at least \(1-\alpha\) under a random rotation of the centered regular simplex cones, all \(n\) closed-cell squared diameters at most \(1-\xi\). For fixed \(\alpha\) and large dimension the gain is \(\Theta(\alpha^2\,4^{-n}n^{-2})\). The polynomial cap is conservative and this bound does not replace the stronger specialized four-dimensional estimates. It concerns centered ball covers, not the different intersection-of-balls problem or unrestricted Borsuk, which [fails in sufficiently high dimension](https://renyi.hu/~simonyi/teaching/S0273-0979-1993-00398-7.pdf).

## 1. Stability of the minimum cone cosine

In a designated cone use its \(n-1\) unit ray vectors \(w_j\), with distinct inner products \(-1/(n-1)\). Write unit directions \(x,y\) as nonnegative linear combinations of these rays, and put \(q=x\cdot y\). The minimum is \(-\gamma\), reached by normalizing the sums of two complementary balanced subsets of the rays. The [virtual-cell large-radius argument](https://github.com/eliottcassidy2000/math/commit/f19fc3ab) already identifies these angular extremizers and the sign of their transverse derivatives. Here is a quantitative version valid before one knows the supports.

**Angular stability.** If \(0\le q+\gamma\le\delta\le10^{-20}n^{-16}\), both unit directions lie within Euclidean distance \(3\sqrt{\delta}\) of the corresponding marks of one balanced partition. The case \(\delta=0\) is the equality classification below.

For that classification, a minimizing pair has \(-1<q<0\): the cone is pointed, and two distinct rays give a negative cosine. If one ray \(w\) is used with positive coefficients by both endpoints, both single-endpoint derivatives vanish. Writing \(P=w\cdot x,\ Q=w\cdot y\), these derivatives are \(Q-qP,\ P-qQ\), so \(P=Q=0\). Now move the endpoints oppositely along \(w\) and renormalize; the cosine becomes \((q-s^2)/(1+s^2)<q\), contradiction. For disjoint supports of sizes \(a,b\) the most negative cosine has magnitude
\[
 \Gamma(a,b)=\sqrt{\frac{ab}{(n-a)(n-b)}},
\]
by minimizing each norm at fixed coefficient sum; equality means uniform coefficients. This magnitude grows in either size. At \(a+b=n-1\) its square is \(ab/(ab+n)\), maximized by the balanced split.

**Coarse trimming.** Put \(s=4\sqrt{n\delta}\). No ray can have coefficient at least \(s\) at both unit endpoints. To prove this, the single-endpoint perturbations at step \(h=\sqrt{\delta}\) in both signs are feasible for a shared ray with these coefficients. As functions of a complex step \(z\) in \(|z|\le1/4\), normalizing either one or both endpoints gives cosine formulas analytic and bounded by 4. Indeed each radicand \(1\pm2Pz+z^2\) has modulus at least \(7/16\), and the numerator has modulus at most \(25/16\) in the two-endpoint case (at most \(5/4\) for one endpoint). Cauchy's coefficient bound gives Taylor remainders at \(|z|\le1/8\) of at most \(128|z|^2\) after the linear term and \(512|z|^3\) after the quadratic term. Since no feasible cosine is below \(-\gamma\), the two first derivatives have absolute values at most \(129\sqrt{\delta}\). Subtracting them gives
\[
 |P-Q|\le 258n\sqrt{\delta}\le1/2
\]
using \(1+q\ge1-\gamma\ge 1/n\).

For opposite perturbations the exact cosine is
\[
 \frac{q+(Q-P)z-z^2}{\sqrt{(1+2Pz+z^2)(1-2Qz+z^2)}}.
\]
Its quadratic coefficient is
\[
 -(1+q)+(1+q)(P-Q)^2+\tfrac12q(P+Q)^2
 \le-\tfrac34(1+q).
\]
Choose the sign of \(z=\pm s\) with nonpositive linear term. As \(s\le1/(2048n)\), the cubic remainder is at most \((1+q)s^2/4\). This gives a feasible decrease at least \(s^2/(2n)=8\delta\), impossible. Trim each shared ray at an endpoint with coefficient less than \(s\), and normalize. The new directions \(x',y'\) moved by at most \(2ns\) each, and the angular excess \(q'+\gamma\) is at most
\[
 \delta+4ns\le17 n^{3/2}\sqrt{\delta}.
\]

**Locate the faces.** For disjoint supports that are not complementary and balanced, there is an angular gap of at least \(1/(2n^3)\). With an unused ray, increasing one support size improves the squared magnitude by at least \(1/n^2\), by the difference formula for \(\Gamma(a,b)^2\). With no unused ray, the product \(ab\) is at least 1 below the balanced product, and the derivative of \(P/(P+n)\) over this range is at least \(1/n^3\). Converting magnitude squared to magnitude loses at most a factor two. The coarse bound is below this gap, so the trimmed supports are complementary and balanced.

On a fixed support, write the coefficient vector with sum one as the uniform vector plus a zero-sum deviation. Their ray images are orthogonal by the Gram identity. For disjoint supports the dot product of the unnormalized coefficient-sum-one vectors is always \(-1/(n-1)\). Thus \(q'=-\gamma\cos\theta_1\cos\theta_2\), where \(\theta_i\) are angles from the balanced marks. Each trimmed direction is within \(2\sqrt{q'+\gamma}\) of its mark, since \(\gamma\ge1/2\).

**Reprice the trimming.** At complementary balanced marks, the single-endpoint derivative of adding a missing unit ray on the other support is
\[
 \frac{n}{(n-k)(n-1)\|W_B\|}\ge\frac1{n^2},
 \qquad W_B=\sum_{j\in B} w_j,
\]
when \(k\) is the size of the endpoint's support; exchange \(k,\ell\) for the other endpoint. This follows directly from \(w_j\cdot W_B=(n-\ell)/(n-1)\), \(w_j\cdot W_A=-k/(n-1)\), and the ray Gram norm. Along the entire trimming path, each normalized direction stays within \(2\sqrt{17 n^{3/2}\sqrt{\delta}}+4ns<1/(50n^2)\) of its mark. The derivative \(w_j\cdot y-(x\cdot y)(w_j\cdot x)\), as a function of the two unit directions, changes by no more than twice the sum of their displacements. For unnormalized ray coefficients one further divides by the current norm (at most 2). Thus every trimmed coefficient reduces cosine at rate at least \(1/(4n^2)\), including along the simultaneous linear trimming path. The total removed mass is at most \(4n^2\delta\), and in particular \(q'\le q\). Combining the resulting movement bound \(8n^2\delta\) with the improved marked distance \(2\sqrt{\delta}\) proves the asserted \(3\sqrt{\delta}\).

The use of an opposing perturbation is akin to the two-endpoint counting in the [affine conflict-graph collision proof](https://github.com/eliottcassidy2000/math/commit/8d70b586): a shared coordinate first has to survive a joint test, not two completely separate support estimates.

## 2. The radius gain

For a same-cone pair at squared distance at least \(1-\zeta\) inside squared radius \(R_0^2+\varepsilon\), write \(\eta=\varepsilon+\zeta\) and assume \(\eta\le 2\cdot10^{-22}n^{-16}\). Such a pair has nonzero radii and negative cosine, since otherwise its squared distance is at most \(2(R_0^2+\varepsilon)<1-\zeta\). The estimate \(\|x-y\|^2\le2(R_0^2+\varepsilon)(1-q)\) gives \(q+\gamma\le8\eta\). Both squared norms are in \([R_0^2-4\eta,R_0^2+\eta]\): the sum of their squared radial deficits from \(R_0^2+\varepsilon\) is at most \(4\varepsilon+\zeta\), by bounding their radius product by \(R_0^2+\varepsilon\) and \(-q\le\gamma\). The stability result puts each endpoint direction within spherical angle at most \(4\sqrt{8\eta}<12\sqrt\eta\) of its matching mark.

Take \(E\) to be the endpoints of all pairs in the set with the indicated squared-distance lower bound and squared norms in the indicated interval; one may take the closure of the diameter-one set first. If \(E\) is empty no such pair occurs. Otherwise set \(C=\{-x/\|x\|:x\in E\}\) and \(f(u)=\max_{c\in C}u\cdot c\). At the directions of these endpoints, \(|f-\gamma|\le40\eta\): use the quotient of the squared distance minus the two squared norms by twice the radius product, bounded above by the global diameter and bounded below by a witness partner. The denominator differs from \(2R_0^2\) by at most \(8\eta\), and the numerator differs from \(1-2R_0^2\) by at most \(9\eta\) in the two one-sided tests. As \(\sqrt{1-\gamma^2}\le2/\sqrt n\), the sine of the nearest-center angle at an endpoint is at most \(2.01/\sqrt n\). Nearest-center angle is 1-Lipschitz on the sphere. Taylor's inequality for cosine, using the angular movement \(12\sqrt{\eta}\), puts each mark in the band \(|f-\gamma|\le40\sqrt{\eta/n}\).

Use the [spherical Voronoi shell estimate](https://github.com/eliottcassidy2000/math/commit/45806320). For half-width \(b\le1/(100n^2)\) and latitude \(\gamma\), the single-mark probability is at most \(4n^2b\). Indeed \(1-\gamma-b\ge1/(2n)\), and the density ratio \((1-(\gamma-b)^2)/(1-(\gamma+b)^2)\) is at most \(1+8nb\); in the shell estimate its power is at most \(e^{4n^2b}<2\). Monitor all \(k\)-subset marks, with weight 1 per mark for \(k<\ell\) or weight \(1/2\) for \(k=\ell\). Every bad pair supplies total weight at least 1 and every mark direction is Haar under rotation. The failure probability is at most \(160n^{3/2}L\sqrt\eta\). Taking \(\varepsilon=\zeta=\xi\) makes this at most \(\alpha\) and respects the small-band and stability assumptions. Assigning ties in the closed cones arbitrarily then gives the claimed strict partition.

## Replay

Numerical checks of the discrete support gap, transverse derivative and explicit small-defect constants in dimensions 3 through 139 (the inequalities above are the proof).

```js
let checks=0;
for(let n=4;n<=140;n++){
 const k=Math.floor((n-1)/2), l=n-1-k;
 const f=(a,b)=>Math.sqrt(a*b/((n-a)*(n-b))), g=f(k,l);
 for(let a=1;a<n-1;a++)for(let b=1;a+b<=n-1;b++){
  if((a===k&&b===l)||(a===l&&b===k))continue;
  if(g-f(a,b)<1/(2*n**3))throw [n,a,b];
  checks++;
 }
 for(const [a,b] of [[k,l],[l,k]]){
  const norm=j=>Math.sqrt(j*(n-j)/(n-1));
  const transverse=(n-b)/((n-1)*norm(b))-g*a/((n-1)*norm(a));
  if(Math.abs(transverse-n/((n-a)*(n-1)*norm(b)))>1e-12||transverse<1/n**2)throw ["derivative",n,a,b];
  checks++;
 }
 const delta=1e-20*n**(-16),s=4*Math.sqrt(n*delta);
 if(!(s<=1/(2048*n)&&258*n*Math.sqrt(delta)<=.5&&
 17*n**1.5*Math.sqrt(delta)<1/(2*n**3)&&
 2*Math.sqrt(17*n**1.5*Math.sqrt(delta))+4*n*s<1/(50*n**2)&&
 8*n*n*delta<=Math.sqrt(delta)))throw ["constants",n];
 checks++;
}
console.log(checks);
```
