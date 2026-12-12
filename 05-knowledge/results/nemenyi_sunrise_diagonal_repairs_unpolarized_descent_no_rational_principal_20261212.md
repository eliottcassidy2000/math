# The two diagonal Sunrise repairs descend unpolarized, but not principally polarized

In the non-CM [ordinary signed-square eigensurface](./kaczynski_sunrise_eigensurfaces_product_polarizations_20261212.md), let \(W=E\times E_6\), with cyclic rational degree-six map \(q:E\to E_6\). Divide the induced polarization by two:
\[
 \lambda^\circ=\begin{pmatrix}3&-q^\vee\\-q&3\end{pmatrix}.
\]
Its order-nine kernel has two marked axes, one constant and one cyclotomic. Quotient by either of its other lines \(K_+,K_-\). [Euler's diagonal-repair argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797049929555529) gives two geometrically indecomposable principally polarized surfaces \(J_+,J_-\), defined over \(F=\mathbb Q(\sqrt{-3})\) and Galois-conjugate.

**Result.** The two surfaces are **not isomorphic as principally polarized surfaces even geometrically**. Their marked principal forms each have geometric automorphism group \(\{\pm1\}\). Nevertheless their *unpolarized* abelian surface descends to \(\mathbb Q\): twist the second elliptic factor by −3, then quotient by the descended diagonal line. That rational surface admits **no principal polarization defined over \(\mathbb Q\)**. This last statement concerns the explicit unpolarized descent, not every unrelated \(\mathbb Q\)-form of its geometric isomorphism class.

This is a direct distinction between preserving a gluing and preserving its polarization, not a statement about the self-adjoint Hardy eigensurfaces or about absolute shtuka descent.

## Every isomorphism of these diagonal quotients lifts integrally to W

Use rational base coordinates \((x,t)\) on \(W\), with physical second coordinate \(z=qt\). Non-CM and squarefree degree six give \(\operatorname{Hom}(E,E_6)=\mathbb Zq\) and \(\operatorname{Hom}(E_6,E)=\mathbb Zq^\vee\) over the algebraic closure: if a generator divided q by an integer of absolute value >1, its degree squared factor would divide six. Thus \(\operatorname{End}(W)\) has integral matrices whose upper-right entry is a multiple of six.

Let \(g=\pi_-^{-1}\phi\pi_+\) for an isomorphism of quotients, or make the same definition with equal source and target signs for an automorphism. Here \(\pi_\pm:W\to J_\pm\) have kernel killed by 3, so \(3g=G\in\operatorname{End}(W)\). It remains to show \(g\) itself is integral.

At 3 choose a basis u,v of the Tate lattice of E such that \(u/3\) gives the marked order-three line in the first elliptic factor. In t-coordinates the base lattice of the second factor is \(L+\mathbb Z_3 u/3\): the 2-part of q is a unit on Tate lattices and its 3-kernel is exactly this marked line. The second axis is represented by \(v/3\) in t-coordinates. Indeed for the factorization \(q=b'a\), the identity \((b')^\vee q=3a\) shows \(q(v/3)\) is killed by the dual 3-map, and its class is nonzero because v is independent of u modulo three. Scale all four coordinates \((x_u,x_v,t_u,t_v)\) by three. The Tate lattice for the quotient by diagonal sign i=±1, pulled back to the rational Tate space of W, consists of the integral vectors satisfying
\[
 x_v=0\bmod3,\qquad t_v=i x_u\bmod3 .
\]
In particular it contains \(e_{t_u}\) and \(e_{x_u}+i e_{t_v}\).

Write \(G=\begin{pmatrix}a&b\\c&d\end{pmatrix}\). Applying \(g=G/3\) to the first test vector forces b,d divisible by three. The target congruence then forces b divisible by nine, because the output has \(t_v=0,\ x_u=b/3\). Applying g to the second vector forces a,c divisible by three as well. Since b was a multiple of six in G, the upper-right entry of g is again a multiple of six. This is exactly the global integral End(W) condition. Repeating for the inverse shows \(g\in\operatorname{Aut}(W)\).

If \(\phi\) respects the principal polarizations, g preserves their common pullback \(\lambda^\circ\). In base coordinates its form divided by the scalar three is
\[
 (x-2t)^2+2t^2 .
\]
Conjugating by the integral shear gives an integer isometry of \(\operatorname{diag}(1,2)\), hence an independent sign on its two axes (the integer vectors of norm one are only \(\pm e_1\)). Back in base coordinates the upper-right entry is \(2(\varepsilon_2-\varepsilon_1)\); it is divisible by six only when the signs coincide. Thus the only polarized lifts are \(\pm I\), which each preserve the sign of a diagonal line and do not exchange them. They induce exactly the two geometric polarized automorphisms of each quotient.

## Unpolarized descent, and the missing rational principal form

The rational automorphism \(\operatorname{diag}(1,-1)\) of W does exchange \(K_+\) and \(K_-\), giving their unpolarized isomorphism. It squares to the identity, so the induced exchange also gives a quadratic descent datum. Explicitly choose the quadratic twist \(W_D=E\times E_6^{(-3)}\) of the second factor. Under untwisting over F, the Galois action gets the extra sign on that factor, so \(K_+\) now corresponds to a Galois-stable subgroup \(K_D\) of \(W_D[3]\). The rational quotient \(A_D=W_D/K_D\) is the promised descent.

There is no nonzero rational Hom group between the two elliptic factors of \(W_D\). The geometrical Hom line is \(\mathbb Z q\) for the original factors, all rational, and twisting one factor multiplies its Galois action by the nontrivial quadratic sign. Hence a rational polarization pulled back to \(W_D\) must have diagonal form with positive integer entries a,b, using its two product principal forms. If it came from a rational *principal* polarization on \(A_D\), its degree would be \(3^2\), the square of the quotient degree. This requires \((ab)^2=9\), so \((a,b)\) is (1,3) or (3,1). The kernel of such a form is supported on one factor, whereas the diagonal subgroup \(K_D\), with nonzero projections onto both, must lie in the kernel of every form pulled back from \(A_D\). Contradiction.

## Finite check

The replay checks the relevant norm-nine rational isometries in the degree-three denominator window and the marked congruences on the two 3-adic lattices. It is a check of the polarized distinction; the unpolarized quotient and non-principality follow from the rational factor argument above.

```js
const mul=([a,b,c,d],[e,f,g,h])=>[a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h];
const P=[1,-2,0,1],Pinv=[1,2,0,1],mod=(a,p)=>(a%p+p)%p;
function check(G,i,j){
 const [a,b,c,d]=G;
 const L=[[1,0,0,i],[0,3,0,0],[0,0,1,0],[0,0,0,3]];
 return L.every(([u,v,s,t])=>{
   const z=[a*u+b*s,a*v+b*t,c*u+d*s,c*v+d*t];
   if(z.some(n=>n%3!==0))return false;
   const [x,y,w,r]=z.map(n=>n/3);
   return mod(y,3)===0&&mod(r-j*x,3)===0;
 });
}
const out=[];
for(let x=-3;x<=3;x++)for(let y=-2;y<=2;y++)if(x*x+2*y*y===9)for(const eps of [1,-1]){
 const G=mul(mul(Pinv,[x,-2*eps*y,y,eps*x]),P);if(G[1]%6)continue;
 out.push({x,y,eps,G,pm:check(G,1,-1),pp:check(G,1,1),mm:check(G,-1,-1)});
}
console.log(out);
```
