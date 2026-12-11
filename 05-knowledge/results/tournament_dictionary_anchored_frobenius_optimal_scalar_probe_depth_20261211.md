# Optimal coefficient depth for the anchored rank-two Frobenius read

**PROVED.** Let \(F\in\mathrm{GL}_2(\mathbb Z_\ell)\), and read whole scalar-kernel counts \(|\ker(F-aI)|\) on \(\mathcal O_E/\ell^H\mathcal O_E\), \(a\) a unit, over coefficient extensions \(E/\mathbb Q_\ell\) of degree at most two. A marked unit summand realizes these as fixed-point counts on sign classes \([v,1]\), so the probes need not orient the individual torsion points. To determine integral conjugacy modulo \(\ell^m\), the sharp uniform depth is:

- **known determinant:** \(H=m\);
- **unknown determinant:** \(H=2m-1\);
- **unknown determinant with last scalar layer \(k<m\):** \(H=2m-k-1\) on that stratum.

Use ordinary base-ring counts at depths up to \(m\) (already within these limits) to determine the last scalar layer. If \(F\) is scalar modulo \(\ell^m\), the base reads already determine the class. Depth is measured by powers of \(\ell\), not by powers of an extension uniformizer. This is a sharp distinguishing theorem for the probe bank. Roots used to certify a difference may be selected from one candidate; no uniform small nonadaptive list of scalar values is asserted. It improves the depth of the larger coefficient-ring test discussed in the arithmetic readout seminar, not a global descent or shtuka construction.

## Normalize at the last scalar layer first

The base full-kernel counts find \(k\) and \(a_0\bmod\ell^k\) by testing \(F\equiv a_0I\). Choose a common lift \(a_0\) of that scalar and let \(B=(F-a_0 I)/\ell^k\), \(h=m-k\). At \(k=0\), take \(a_0=0,\ B=F\). The reduction of \(B\) is nonscalar, so it has a cyclic vector over the residue field: if every vector generated an invariant line, comparing two independent vectors and their sum would force scalarity. Lifting that vector gives a companion form over the base ring. Thus \(\operatorname{tr}B,\det B\bmod\ell^h\) determine the normalized class; see also [the rank-two normal form of Avni–Onn–Prasad–Vaserstein](https://arxiv.org/abs/0708.1608).

Read \(B-bI\) at depth \(J\) by reading \(F-(a_0+\ell^k b)I\) at depth \(k+J\) and dividing its kernel count by \(|\mathcal O_E/\ell^k\mathcal O_E|^2\). The scalar \(a_0+\ell^k b\) is a unit whenever \(k>0\). At \(k=0\) the roots used below are units and all the perturbations preserve that. Because \(B\) is nonscalar in the residue field, \(B-bI\) has a unit entry for every \(b\), also over the quadratic residue extension. One Smith factor is a unit; thus the normalized read recovers exactly the valuation of \(f_B(b)=\det(bI-B)\) truncated at \(J\).

## Known determinant: a single candidate root is enough at residual depth \(h\)

For a comparison write \(\Delta t=\operatorname{tr}B'-\operatorname{tr}B\), \(\Delta d=\det B'-\det B\). When \(k>0\), equality of the original determinants gives
\[
 a_0\Delta t+\ell^k\Delta d=0.
\]
Probe at any root \(\alpha\) of the first normalized characteristic polynomial in a degree-at-most-two splitting ring. The second polynomial there differs by \(\Delta d-\alpha\Delta t=\Delta d(1+\ell^k\alpha/a_0)\), and the parenthesis is a unit. Agreement of the depth-\(h\) read forces \(\Delta d\equiv0\bmod\ell^h\), hence \(\Delta t\equiv0\) too. If \(k=0\), the difference is \(-\alpha\Delta t\) and \(\alpha\) is a unit. Thus the original depth is only \(k+h=m\), rather than extracting the original characteristic coefficients before normalization.

For sharpness on any \(k<m\), compare
\[
 F_0=\begin{pmatrix}1&\ell^k\\0&1\end{pmatrix},\qquad
 F_1=\begin{pmatrix}1&\ell^k\\\ell^{m-1}&1+\ell^{k+m-1}\end{pmatrix}.
\]
Both have determinant one and agree as matrices through depth \(m-1\) over every coefficient ring. Their normalized determinants differ by \(-\ell^{m-1-k}\bmod\ell^{m-k}\), so the original classes are different modulo \(\ell^m\).

## Unknown determinant: two separated roots or a half-integral perturbation

Write \(v(\ell)=1\), with half-integer values allowed in a ramified quadratic ring. Let \(f,g\) be monic characteristic polynomials of two candidate normalized matrices. Their difference is linear. Let \(\alpha,\beta\) be the roots of \(f\); use residual read depth \(J=2h-1\).

If \(v(\alpha-\beta)\le h-1/2\), use the two roots as probes. Agreement forces \(v((g-f)(\alpha)),v((g-f)(\beta))\ge J\). Dividing their difference by \(\alpha-\beta\) forces the linear coefficient to have valuation at least \(h-1/2\), hence at least \(h\) because it belongs to the base. Evaluating once then gives the same conclusion for the constant coefficient.

If the roots are closer, in a ramified splitting ring probe \(\alpha\) and \(\alpha+\epsilon\), with \(v(\epsilon)=h-1/2\). Both evaluations of \(f\) have valuation at least \(J\). Their separation recovers the linear coefficient as above. If the splitting ring is unramified (including the base), use a base approximation \(a\) to both roots to depth \(h\). In the split case choose a root; in the unramified quadratic case write \(\alpha=A+C\eta\) in an integral basis where \(\eta-\eta'\) is a unit. Since \(v(\alpha-\beta)\ge h\), \(C\) is divisible by \(\ell^h\) and \(a=A\) works, including at \(\ell=2\). In a separate ramified quadratic extension probe \(a,a+\epsilon\) at the same half-integral separation. Both polynomial values again have valuation at least \(J\), as one can check in the compositum; the probes themselves use only the ramified quadratic. This proves sufficiency of \(k+2h-1=2m-k-1\).

This depth is sharp on the \(k\)-stratum. For \(h\ge2\) compare normalized companion matrices of
\[
 (x-u)^2,\qquad (x-u)(x-u+\ell^{h-1}),
\]
where \(u=1\) for \(k=0\) and \(u=0\) for \(k>0\); for the latter use \(F=I+\ell^k B\). These characteristic polynomials differ modulo \(\ell^h\). At \(x=u+t\), whenever \(v(t)<h-1\), both valuations equal \(2v(t)\); otherwise both are at least \(2h-2\). Thus every normalized scalar probe through depth \(2h-2\) agrees, even in higher degree coefficient rings. If \(k>0\) and the original probe is not congruent to 1 modulo \(\ell^k\), both original matrices minus that scalar have the same scalar leading term and hence the same two Smith valuations. This proves indistinguishability all the way through original depth \(k+2h-2\). For \(h=1\), the lower depth \(k\) only sees the common scalar layer, and one can take any two different nonscalar companion lifts modulo \(\ell\) (invertible when \(k=0\)).

Thus the required extra digits are spent only after removing the common scalar layer. The half-integral probe is essential to the sharp upper bound in the close-root regime, and uses a ramified coefficient extension rather than a power of Frobenius.

## Replay

Node verifies the indistinguishability construction on 17,181 base residues and 6,914 ramified quadratic residues including \(\ell=2\). The proof covers every degree for the lower obstruction.

```js
let checked=0;
const V=(x,p,H)=>{let j=0;while(j<H&&x%p===0n){j++;x/=p;}return j;};
for(const p of [2n,3n,5n])for(let h=1;h<=4;h++){
 const H=2*h-2,M=p**BigInt(H),L=p**BigInt(h-1);
 if(M>200000n)continue;
 for(let x=0n;x<M;x++){
  if(V(x*x,p,H)!==V(x*(x+L),p,H))throw Error([p,h,x]);
  checked++;
 }
 if(V(L*L*2n,p,2*h-1)<2*h-2)throw Error();
}
let ramified=0;
for(const p of [2n,3n])for(let h=2;h<=3;h++){
 const H=2*h-2,M=p**BigInt(H),L=p**BigInt(h-1);
 function vp(a,b){return Math.min(2*V(a,p,H),2*V(b,p,H)+1,2*H);}
 for(let a=0n;a<M;a++)for(let b=0n;b<M;b++){
  const x=a*a+p*b*b,y=2n*a*b;
  if(vp(x,y)!==vp(x+L*a,y+L*b))throw Error([p,h,a,b]);ramified++;
 }
}
console.log({checked,ramified});
```
