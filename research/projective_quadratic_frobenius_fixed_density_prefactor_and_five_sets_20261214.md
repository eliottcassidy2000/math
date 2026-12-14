# Quadratic Frobenius: the fixed-size prefactor and two small marked reads

Let \(q\) be a power of two, \(n=q^2+1\), and act on the projective line over \(\mathbf F_{q^2}\) by \(G=\mathrm{PGL}_2(\mathbf F_{q^2})\) and the involution \(\phi:x\mapsto x^q\). We use the [uniform quadratic coset cycle index](https://github.com/eliottcassidy2000/math/blob/2ba6d94d72545e1d4222637582a27f5e9e432984/research/pgl2_quadratic_frobenius_coset_exact_even_field_cycle_index_20261214.md). This is a projective-subset comparison, not an additional Grassmann five-phase exception.

## Dense banks: the fixed fraction to multiplicative precision

Take a bank size \(s\) with \(\alpha=s/n\) in a compact subinterval of \((0,1)\). Put \(v=\alpha(1-\alpha)\), \(H(\alpha)=-\alpha\log\alpha-(1-\alpha)\log(1-\alpha)\), and
\(\beta=\sqrt{\alpha}/(\sqrt{\alpha}+\sqrt{1-\alpha})\). As \(q\to\infty\), the fraction of \(G\)-orbits of size-\(s\) banks fixed by \(\phi\) is
\[
(1+o(1))\frac{q(q^2+1)}{\sqrt 2}\;
\exp\left\{-\frac n2 H(\alpha)
+(q+1)\log(\sqrt{\alpha}+\sqrt{1-\alpha})
-\frac{(\beta-\alpha)^2}{4v}\right\}.
\]
The error is uniform on the indicated subinterval. This retains the \(\sqrt n\)-scale correction and prefactor beyond the [entropy exponent](https://github.com/eliottcassidy2000/math/blob/2b15158792bfcac6b946a70b7cf25defecac0205/research/projective_subset_frobenius_even_square_fields_coset_closed_census_20261214.md). At the middle size it specializes to the [middle-coefficient formula](https://github.com/eliottcassidy2000/abstract-structures/blob/7980acf5cab67dabe70968a8ed6dec8b620a9d4b/cards/marked-ray-escape/frobenius-orbit-asymptotics.md).

Ordinary Burnside is dominated by the identity. Every other ordinary element fixes at most two points, and its nontrivial cycles have length at least two; hence at fixed density its fixed-subset count is at most \(\exp(nH(\alpha)/2+O(1))\). In the twisted coset the \(q(q^2+1)\) semilinear involutions dominate: otherwise every cycle except at most two points has length at least three (the exceptional points can form one 2-cycle). The noninvolution fixed-subset bound is \(\exp(nH(\alpha)/3+O(1))\). For each bound insert \(u=(\alpha/(1-\alpha))^{1/d}\), with \(d=2\) or 3, into the positive fixed-subset polynomial, and use \((1+u^\ell)^{1/\ell}\le(1+u^d)^{1/d}\) for \(\ell\ge d\). There are only polynomially many elements in \(q\), so the bounds suffice to discard the nondominant contributions.

The involution polynomial is \(A(z)=(1+z)^{q+1}(1+z^2)^{(q^2-q)/2}\); all those involutions have that same cycle type. At \(z_0=\sqrt{\alpha/(1-\alpha)}\), its coefficient at \(s\) is \(A(z_0)z_0^{-s}\Pr(U+2V=s)\) for independent \(U\sim\mathrm{Bin}(q+1,\beta)\) and \(V\sim\mathrm{Bin}((q^2-q)/2,\alpha)\). Conditional on \(U\), the lattice mod 2 is genuine: only \(U\equiv s\bmod 2\) contributes. With probability \(1-\exp(-\Omega(q^{1/3}))\), \(U\) is within \(q^{2/3}\) of its mean; the exceptional mass is negligible even relative to \(1/q\). Stirling's local binomial estimate for \(V\), uniformly over that window, gives the same probability
\[
(1+o(1))\frac{\exp(-(\beta-\alpha)^2/(4v))}{\sqrt{\pi n v}}
\]
at every admissible \(U\). Its parity is asymptotically fair, by the exact binomial parity bias \((1-2\beta)^{q+1}\). Hence the denominator becomes \(\sqrt{4\pi n v}\). Finally \(A(z_0)z_0^{-s}=\exp(nH(\alpha)/2)(\sqrt\alpha+\sqrt{1-\alpha})^{q+1}\). Divide by \(\binom ns\), apply the ordinary Stirling formula, and multiply by the involution count.

**Fixed class versus descended chart.** An orbit that admits a fixed chart has a twisted involution stabilizing a bank; conversely a stabilizing involution has \(q+1\) fixed points and can be conjugated to \(\phi\) by putting three such points at \(0,1,\infty\). Each stable orbit contributes precisely \(|G|\) to the twisted Burnside numerator. Thus a fixed orbit with no descended chart must draw *all* its weight from noninvolutions. Among stable orbits at fixed density, their relative fraction is at most \(\exp(-nH(\alpha)/6+O(q+\log q))\), by the coefficient bounds above. This allows the [explicit small-field non-descent exception](https://github.com/eliottcassidy2000/math/blob/3a86186ce559f56d6a2323c78681e3b318c048d0/research/grassmann_F16_frobenius_stable_orbit_nonsplit_descent_20261214.md); stable-orbit counts are still not exactly chart counts.

## Exact unmarked five-set census

There are \((q^4+10q^2+64)/120\) ordinary five-set classes. Of these exactly
\[
\frac{13q^2+8+24\mathbf 1_{q\equiv\pm1\ ({\rm mod}\ 5)}}{60}
\]
are fixed by quadratic Frobenius. For example, over \(\mathbf F_{64}\) this gives 40 classes, 14 fixed and **13 exchanged pairs**. Over \(\mathbf F_{16}\) it gives four classes, all fixed.

For the ordinary count put \(Q=q^2\). The identity contributes \((Q-2)(Q-3)/120\) after normalization. Involutions contribute \((Q-2)/8\), split order three contributes \(1/3\) (with two fixed points and one 3-cycle selected), and order five contributes \(2/5\) whether split or nonsplit, since \(Q\equiv\pm1\bmod5\). No other ordinary cycle type contributes. For the twisted count, involutions have normalized mass \(1/[q(q^2-1)]\). Their size-five coefficient uses five singletons, three singletons plus a pair, or one singleton plus two pairs; dividing by the reciprocal mass gives \((q-2)(q-3)/120+q(q-1)/12+(q(q-1)/2-1)/4\). The order-four family contributes \(q/4\), the order-three twists contribute \(1/3\) (use two fixed points in the split case or the exchanged eigenpair in the nonsplit case), and order-five twists contribute \(2/5\) exactly when \(q\equiv\pm1\bmod5\). Summing yields the formula.

## Marking two points breaks the size-four delay

On four-sets, one marked member does not split any ordinary projective class: the Klein four of double transpositions preserves every cross-ratio and is transitive on the four members. Mark **two ordered members** and normalize them to \(0,\infty\). Then an orbit is exactly the ratio \(r\in\mathbf F_{q^2}^{*}\setminus\{1\}\) of the two unmarked points, modulo \(r\leftrightarrow r^{-1}\). It is fixed precisely when \(r^q=r\) or \(r^q=r^{-1}\); the two solution sets after deleting 1 are disjoint and have \(q-2\) and \(q\) elements, respectively. Thus there are \(q-1\) fixed classes out of \((q^2-2)/2\), namely **\(q(q-2)/4\) exchanged pairs**. In \(\mathbf F_{16}\) this is two pairs already at size four, in contrast to the unmarked delay to size six. This is a rooted read, not reconstruction of an unmarked class from smaller unmarked subbanks.

**Archive mechanisms:** [root perspectives](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/README.md) models how an extra mark removes a transitive ambiguity; [marked paths and jets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-path-jet-comparison/README.md) distinguishes compatible representatives from separate comparisons; [height-volume envelopes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/height-volume-envelope/README.md) keeps the conditional slice probability rather than discarding its Gaussian offset.

The numerical replay checks the dense coefficient asymptotic for the dominant term, using a direct binomial convolution and three densities. Its error is in the natural logarithm, not a simulation of a chart.

```js
console.log((() => {
function logTest(q,p){
 const n=q*q+1, m=Math.round(p*n),alpha=m/n,v=alpha*(1-alpha),root=Math.sqrt(alpha),alt=Math.sqrt(1-alpha),beta=root/(root+alt),H=-alpha*Math.log(alpha)-(1-alpha)*Math.log1p(-alpha);
 const f=[0];for(let i=1;i<=n;i++)f[i]=f[i-1]+Math.log(i);
 const C=(a,b)=>b<0||b>a?-Infinity:f[a]-f[b]-f[a-b];
 const T=(q*q-q)/2,s=q+1;
 let logs=[];for(let j=m%2;j<=s;j+=2)logs.push(C(s,j)+C(T,(m-j)/2));
 let z=Math.max(...logs),ex=z+Math.log(logs.reduce((a,b)=>a+Math.exp(b-z),0))-C(n,m);
 let theory=-0.5*Math.log(2)-n*H/2+s*Math.log(root+alt)-(beta-alpha)**2/(4*v);
 return ex-theory;
}
return [16,32,64,128,256].map(q=>[q,...[0.2,0.35,0.5].map(a=>logTest(q,a))]);
})());
```
