# A moving rational pencil leaves a torus-residue obstruction for planar Keller maps

Let \(F:\mathbb A^2_{\mathbb C}\to\mathbb A^2_{\mathbb C}\) be polynomial with \(\det DF=1\), and suppose a nonconstant rational function \(h\) satisfies
\[
h\circ F=\phi\circ h,\qquad \phi\in\mathrm{PGL}_2(\mathbb C).
\]
[Shannon's invariant-pencil theorem](https://github.com/eliottcassidy2000/math/commit/23547ad38896d7e6e20f6e7cfaab341e61334d6d) treats \(\phi=\mathrm{id}\). Here the base is allowed to move.

**Result.** If \(\phi\) is conjugate to a translation, \(F\) is a polynomial automorphism. If \(\phi\) is conjugate to \(t\mapsto at\) and \(F\) has generic degree \(d>1\), then there are an integer \(j\) and a positive integer \(\ell\), specified below, with
\[
a^{\,j+2\ell}d^{2\ell}=1.
\]
In particular \(F\) is an automorphism whenever \(|a|=1\), \(a\) is transcendental, or \(a\) is an algebraic unit. In the remaining cases a hypothetical noninvertible map must have geometric generic fiber a punctured line and a relative area form with logarithmic poles at both ends. This is a restricted global invertibility test, not the planar Jacobian conjecture.

## Keep the relative map over the moving base

Conjugate \(\phi\) by a Möbius change of \(h\) so that it is affine, \(\phi(t)=at+b\). Write \(h=A/B\) in lowest terms. The polynomial identities have the form
\[
B\circ F=c B,\qquad A\circ F=c(aA+bB)
\]
with a nonzero constant \(c\): an initial common polynomial factor would send a whole irreducible plane curve into the finite set \(A=B=0\), impossible for the quasi-finite étale map \(F\). Thus the principal affine chart \(B\ne0\) maps into itself over the affine base automorphism. The relative area form \(\omega\) on its smooth generic fiber is defined by \(dh\wedge\omega=dx\wedge dy\). By the chain rule,
\[
F^*\omega=a^{-1}\omega.
\]

Let \(K=\mathbb C(h)\) and let \(L\) be its relative algebraic closure in \(M=\mathbb C(x,y)\); write \(\ell=[L:K]\). The induced pullback maps \(L\) into itself, and is an automorphism \(\sigma\) there because it is an automorphism on \(K\) and preserves this finite extension degree. Over \(L\), the generic curve with function field \(M\) is geometrically integral, and \(F\) induces an étale map to the conjugate generic curve (equivalently, base change the diagram and examine a component). The source and target have the same genus and number of punctures: conjugating the coefficients by a field automorphism does not change them. The degree on these curves is \([M:F^*M]\), since the pullback is already onto the field of constants \(L\).

For a smooth affine curve of genus g and r punctures, the projective extension has ramification over the r target punctures of total order at least \(r(d-1)\), insofar as their preimages lie among the r source punctures. By [Riemann–Hurwitz](https://stacks.math.columbia.edu/tag/0C1B), this forces \(d=1\) if \(2-2g-r<0\). When \(g=0,r=1\), an étale morphism of affine lines is degree one. Thus the only case that can have \(d>1\) is \(g=0,r=2\).

## The pole orders and the residue norm

Over \(\bar L\) that last case is \(\mathbb G_m\), with map \(u\mapsto c_0u^{\pm d}\) after coordinates. The form \(\omega\) has no zeros or poles on the affine part. If its two boundary orders are \(k_1,k_2\), then under pullback the unordered pair of shifted orders \(\{k_i+1\}\) is multiplied by \(d\). The target has the same unordered pair as the source, and the factor \(a^{-1}\) does not change the orders. So for \(d>1\) both shifted orders are zero. The form has precisely two simple poles and opposite nonzero residues.

If \(\rho\) is either geometric residue, \(\rho^2\in L^\times\) even for a nonsplit pair of punctures: Galois can only interchange the residues. The residue pullback at either end multiplies by the ramification index \(d\), and the target residue is a conjugate of the source residue under \(\sigma\), up to sign. Therefore
\[
\rho^2=a^2 d^2\,\sigma(\rho^2).
\]
Take the field norm \(U=N_{L/K}(\rho^2)\in\mathbb C(t)^\times\). Norm commutes with \(\sigma\), since it is the determinant of multiplication transported by the field automorphism. We obtain
\[
 U(t)=a^{2\ell}d^{2\ell}U(at+b).
\]
If \(a=1\), the ratio \(U(t+b)/U(t)\) tends to one at infinity, so \(d=1\). For \(a\ne1\), use the fixed point to set \(b=0\); writing \(U(t)\sim c_1t^j\) at infinity gives the claimed equation. If \(|a|=1\) the modulus alone excludes \(d>1\). For algebraic units, every integer power remains a unit whereas \(d^{-2\ell}\) is not a unit for \(d>1\); a transcendental \(a\) cannot have any nonzero algebraic power. The exponent zero would also force \(d=1\).

When \(d=1\), return to the affine plane as in Shannon's proof: a birational quasi-finite étale map is an open immersion by [Zariski's Main Theorem](https://stacks.math.columbia.edu/tag/05K0); the image cannot omit a curve (whose defining polynomial would become a nonconstant unit), and removing finitely many points does not change the affine plane coordinate ring.

## Boundary of the method

This is genuinely a plane test. On \(\mathbb A^1\times\mathbb G_m\), the map \((t,u)\mapsto(t/d,u^d)\) preserves \(dt\wedge du/u\) for every positive integer \(d\), is étale, and is not invertible. Here \(a=1/d\) and \(U\) is constant. It does not give a polynomial counterexample on \(\mathbb A^2\); it shows why the generic torus and area read alone cannot remove the resonance.

Exact arithmetic replay for the shifted-order gate and the resonant \(a=1/d\) model (the geometric proof above is independent of it):
```js
const pow=(a,b)=>b>=0?[a**BigInt(b),1n]:[1n,a**BigInt(-b)];
let orders=0,resonant=0,nonresonant=0;
for(let d=2;d<=18;d++)for(let j=-20;j<=20;j++){
 if((Math.abs(d*j)===Math.abs(j))!==(j===0))throw Error("order gate");
 orders++;
}
for(let d=2;d<=18;d++)for(let l=1;l<=9;l++)for(let j=-20;j<=20;j++){
 const [n,m]=pow(BigInt(d),-(j+2*l));
 const equal=n*BigInt(d)**BigInt(2*l)===m;
 if(equal!==(j===0))throw Error("residue norm check");
 if(equal)resonant++;else nonresonant++;
}
return {orders,resonant,nonresonant};
```

Archive cues: [the level-11 elliptic Tate gluing test](https://github.com/eliottcassidy2000/math/commit/69b59fd79492397816ac46e29046aedca139dc8c) suggested keeping the two-end mark when passing through field descent; [Petersen quotient and path rigidity](https://github.com/eliottcassidy2000/math/commit/30209429363068889b5a98516a6e7628503e9734) suggested distinguishing a geometric component from its quotient; [overlapping tile-anchor cores](https://github.com/eliottcassidy2000/math/commit/0d76502939ea3149ba94fcc73b62f8ddac40bceb) suggested retaining the residue pair after the coarse puncture count stops. These are prompts, not theorem transfers.
