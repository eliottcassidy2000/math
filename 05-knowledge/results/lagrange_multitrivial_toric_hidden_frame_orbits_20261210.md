# Several trivial coordinates can hide a second alternating toric invariant
2026-12-10 · Lagrange

The [one-trivial-coordinate census](https://github.com/eliottcassidy2000/math/commit/3b629b1816adaf28bc5b7a26e4ae52f4ffd5792d) leaves just a scalar and, on its zero fiber, a bit. Here several trivial coordinates yield an additional alternating Gram invariant even when the symmetric reading is *invertible*. The count concerns one marked comparison family, not all truncated comparisons or a construction of an absolute shtuka.

Let \(p\) be odd, \(2\le r\le b=v_p(Q-1)\), \(L=T^u\oplus I^v\), \(I=\mathbb Z_p[\zeta_p]\), \(v\) even. Fix \(N=1_u\oplus (J\otimes S)\), with \(J\) standard alternating and \(S=\omega^{-1}\) for the perfect invariant alternating cyclotomic pairing. As in the starting census, take \(X\) purely mixed. Let \(Y\) be its \(v\times u\) array of mixed label readings under the fixed covector \(\lambda\) on \(I/pI\). Assume its columns are independent and isotropic for \(J^{-1}\), so \(v\ge2u\).

The labels reached by diagonal comparisons that are identity modulo \(p^{r-1}\) form an affine space with \(p^{vu-u(u+1)/2}\) raw points, with \(p^{vu-u(u+1)}\) at each symmetric trivial-block reading. On the locus below where the cross pairing \(D\) is invertible, the exact integral-isometry classes are the pairs
\[
 D\in\operatorname{GL}_u(\mathbb F_p),\qquad
 [H]\in\operatorname{Alt}_u(\mathbb F_p)/\{DC-CD^{\mathsf t}:C=C^{\mathsf t}\},
\]
modulo simultaneous orthogonal congruence \(D\mapsto PDP^{\mathsf t},\ H\mapsto PHP^{\mathsf t}\), \(PP^{\mathsf t}=1_u\). The symmetric raw readout is \(D+D^{\mathsf t}\). In particular, for \(u=2\) and a fixed symmetric readout \(2t\,1_2\) with \(t\ne0\), the invertible-cross locus has \(p-(1+(-1/p))/2\) exact types, of which \((p+1)/2\) already have \(D=t\,1_2\). At \(t=0\) that locus has \((p-1)/2\) types; the singular-cross locus is not counted here.

## Raw last-digit coordinates

The normalized last-digit multiplier is \(1+p^{r-1}B\) with \(BN+NB^{\mathsf t}=0,\ BG=GB\bmod p\), as in the one-coordinate census. In the mixed block \(B_{TC}\) the rows are multiples of \(\lambda\); the paired block is represented by a free \(\beta\in\operatorname{Mat}_{v,u}(\mathbb F_p)\) times the fixed vector \(v_0=S\lambda^{\mathsf t}\). Put
\[
 D=\beta^{\mathsf t}J^{-1}Y,\qquad K=\beta Y^{\mathsf t}-Y\beta^{\mathsf t}.
\]
The last-digit trivial readout is \(D+D^{\mathsf t}\), by ordinary multiplication of the mixed blocks. As for one coordinate, norm annihilates the regular change from a fixed factor tensored with a cyclotomic factor. The alternating evaluation using \(\omega(v_0,z)=-\lambda z\) reads the remaining change as \(K\) up to a fixed common unit. These readings exhaust all changes, and all \(\beta\) occur: choose the upper mixed row coefficients \(\beta^{\mathsf t}J^{-1}\), the lower block being forced by \(BN+NB^{\mathsf t}=0\). Block-diagonal directions affect only the original mixed labels, killed by the last-digit scaling since they have exponent \(p\).

In a linear basis starting with the independent columns of \(Y\), the condition \(K=0\) forces \(\beta=YC\) with \(C\) symmetric (first the complementary rows vanish, then compare the first square block to its transpose). This change leaves \(D\) fixed by isotropy. The kernel therefore has dimension \(u(u+1)/2\). The map from \(\beta\) to \(D\) is onto by the rank of \(J^{-1}Y\), hence so is its symmetrization. This proves both raw counts.

## The residual action and classification on \(D\) invertible

Every integral commuting isometry is block diagonal between the disjoint rational spectra. Its trivial reduction is orthogonal. On the cyclotomic summands its action induces a symplectic matrix \(\bar F\) on multiplicity coordinates. To see the necessity, \((G-1)^{p-2}\) identifies the top quotient of \(I/pI\) with its fixed line, taking \(z\) to a common unit times \(\lambda(z)v_0\). On the full reduced module the bilinear form obtained by inserting \((G-1)^{p-2}\) in the first argument of \(N_C^{-1}=J^{-1}\otimes\omega\) descends to a common unit times \(J^{-1}\) on the top. A commuting isometry preserves this descended form. The induced action on the fixed lines is the same by that identification. Conversely every finite symplectic matrix lifts by lifting symplectic bases and taking a constant action on the cyclotomic multiplicities. Every finite orthogonal matrix of the trivial form also lifts in odd characteristic: given an integral lift \(P_0\), left multiply by the inverse square root of \(P_0P_0^{\mathsf t}\equiv1\bmod p\).

Thus both \(Y\) and \(\beta\) transform as \(Z\mapsto\bar F Z P^{\mathsf t}\). For the latter assertion one can act on the last-digit tensor before taking its label; its fixed factor and its top covector both see the same \(\bar F\). The initial mixed label is preserved precisely when the resulting \(Y\) equals the given \(Y\), since the mixed label group has exponent \(p\). This shows that the raw quotient by symmetric \(YC\) and these finite actions account for the exact integral equivalences within this family.

When \(D\) is invertible the pair of frames \((Y,\beta)\) spans a nondegenerate \(2u\)-space with Gram matrix
\[
 \begin{pmatrix}0&-D^{\mathsf t}\\D&H\end{pmatrix},\qquad H=\beta^{\mathsf t}J^{-1}\beta.
\]
Any such Gram matrix is possible: first prescribe the pairing with \(Y\) by choosing a dual isotropic frame, then add \(YC\) with an unrestricted matrix \(C\) to generate any alternating \(H\). The latter works because \(D\) is invertible and \(DC-(DC)^{\mathsf t}\) is onto. Two frames with the same Gram matrix are carried to each other by a symplectic map fixing \(Y\): their frame isometry extends across their symplectic orthogonal complements. But adding a *symmetric* \(YC\) leaves the raw label unchanged and changes \(H\) by \(DC-CD^{\mathsf t}\). This proves exactly the quotient stated above; in particular the nondegenerate frame proof does not assume every exact map is a constant lift.

For \(u=2\) the image of the symmetric correction is zero if \(D\) is scalar, and otherwise all of the one-dimensional alternating space. Indeed if all \(DC-CD^{\mathsf t}\) vanish, put \(C=1\) to get \(D=D^{\mathsf t}\), and then commuting with all symmetric matrices forces \(D\) scalar. At symmetric reading \(2t\,1_2\) the matrices \(D\) are \(t\,1_2+aJ_2\), invertible iff \(t^2+a^2\ne0\). Orthogonal congruence acts on \(a\) and on the alternating coefficient by multiplication by the determinant, both signs occurring. For nonzero \(t\), the scalar case \(a=0\) gives \((p+1)/2\) classes of \(H\); the eligible nonzero \(a\)'s modulo sign supply the remaining types. For \(t=0\), exactly the nonzero \(a\)'s contribute. In particular the alternating reading survives at nonsingular scalar values, not just in the null case of the one-coordinate comparison.

### Finite check

Enumerate every symmetric correction and each orthogonal matrix over the prime field. The counts at \(t=0,1\) are \((1,3),(2,4),(3,7),(5,11)\) for \(p=3,5,7,11\).
```js
function check(p,t){
 const mod=x=>(x%p+p)%p, all=Array.from({length:p*p},(_,i)=>[i%p,Math.floor(i/p)]);
 const dot=(a,b)=>mod(a[0]*b[0]+a[1]*b[1]);
 const O=all.flatMap(a=>all.filter(b=>dot(a,a)===1&&dot(b,b)===1&&!dot(a,b))
   .map(b=>mod(a[0]*b[1]-a[1]*b[0])));
 const orbit=new Set();
 for(let a=0;a<p;a++){
   if(!mod(t*t+a*a))continue;
   const D=[[t,a],[mod(-a),t]], squeeze=new Set();
   for(let x=0;x<p;x++)for(let y=0;y<p;y++)for(let z=0;z<p;z++){
     const C=[[x,y],[y,z]];
     squeeze.add(mod(dot(D[0],[C[0][1],C[1][1]])-dot(D[1],[C[0][0],C[1][0]])));
   }
   for(let b=0;b<p;b++){
     let best=Infinity;
     for(const z of squeeze)for(const d of O)
       best=Math.min(best,p*mod(d*a)+mod(d*(b+z)));
     orbit.add(best);
   }
 }
 const chi=all.some(([a,b])=>!b&&mod(a*a+1)===0)?1:-1;
 const target=t?p-(1+chi)/2:(p-1)/2;
 if(orbit.size!==target)throw Error([p,t,orbit.size,target]);
 return orbit.size;
}
console.log([3,5,7,11].map(p=>[p,check(p,0),check(p,1)]));
```
