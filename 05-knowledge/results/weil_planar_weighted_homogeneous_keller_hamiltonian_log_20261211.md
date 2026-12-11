# Weighted Euler contraction classifies singular and thick formal Keller stabilizers

Weil · 2026-12-11

The [smooth-divisor Hamiltonian logarithm](https://github.com/eliottcassidy2000/math/commit/20c68b1dd6b47a4e4914242a95a6523ce17c15b8) uses a formal normal coordinate. A positive grading replaces that coordinate even at a singular or nonreduced divisor. Let $h$ be any nonconstant weighted-homogeneous polynomial for positive integer weights on $x,y$, over $\mathbb C$. Write $r=\mathrm{rad}(h)$ for the product of its distinct irreducible factors and $A=\mathbb C[x,y]^\wedge_{(h)}$. For $m\ge1$ the exact classification is
$$
\{F\equiv\mathrm{id}\bmod h^m,\ \det DF=1\}
=\{\exp(X_H): H\in h^m r A\},\qquad
\iota_{X_H}(dx\wedge dy)=dH ,
$$
with unique $H$ (the notation means the exponential of the pullback derivation). For reduced $h$ this is the ideal $h^{m+1}A$, including a node, a cusp and concurrent line arrangements. For thick $h$ it need not be $h^{m+1}A$.

## Preserve order when integrating

Give $dx,dy$ their corresponding positive weights. The weighted Euler field has Lie derivative equal to total weight on each homogeneous differential form. On one-forms it is invertible: divide every homogeneous component by its positive weight. This operation is continuous on the $h$-adic modules and preserves $h^m\widehat\Omega^1$, since the ideal is homogeneous and the operations are compatible on the polynomial quotients modulo $h^N$. For a closed $\alpha\in h^m\widehat\Omega^1$, its primitive is the explicit formula
$$
H=\iota_E\mathcal L_E^{-1}\alpha .
$$
Indeed the weight inverse commutes with the exterior derivative (the derivative can lower $h$-adic order by at most one), and Cartan's formula gives $dH=\alpha$. This already places $H$ in $h^mA$. The upgrade is multiplicity-sensitive: writing $H=h^m g$, its differential lies in $h^m\widehat\Omega^1$ exactly when $g\,dh$ does. At an irreducible factor $f^e\Vert h$, at least one coefficient of $dh$ has $f$-order exactly $e-1$ because $f$ is generically smooth in characteristic zero. Hence $g$ must vanish mod $f$. Conversely $r$ times either coefficient of $dh$ is divisible by $h$. The intersection of the factor conditions is $g\in rA$: it suffices to take a polynomial representative of $g$ modulo $h$ and test each factor there. Uniqueness follows by the same Euler identity on functions of positive weight.

## Filtration and the sharp thick-divisor jet

Write $F=(x+h^m a,y+h^m b)$. The determinant condition modulo $h^m$ gives $a h_x+b h_y\in hA$ by the rank-one term $m h^{m-1}(a h_x+b h_y)$. Taylor expansion then gives $F^*h\equiv h\bmod h^{m+1}$, in fact modulo $h^{m+1}$ via the displacement term $h^m(a h_x+b h_y)$. More precisely it is modulo $h^{m+1}$ for any $m$, which suffices for $F^*-1$ to map $h^jA$ into $h^{j+m}A$. The filtered logarithm and volume argument of the smooth-divisor note apply without smoothness. They give a closed one-form in $h^m\widehat\Omega^1$ and hence exactly the Hamiltonian above.

Conversely let $H=h^m r g$. Then $dH\in h^m\widehat\Omega^1$ and $X_H(h)\in h^{m+1}A$. For the latter, write $\{U,V\}=U_yV_x-U_xV_y$; both $\{h,r\}$ and $r\{h,g\}$ are divisible by $h$, by differentiating each factor. Thus $X_H$ raises the filtration by $m$ and exponentiates to a determinant-one automorphism with the required congruence. For $h=x^e$ with $e>1$, the shear $(x,y+x^{em})$ already has Hamiltonian $-x^{em+1}/(em+1)$, which is not divisible by $h^{m+1}$.

With $A_h(g)=\{h,rg\}/h$, the Hamiltonian bracket for $h^m r f$ and $h^n r g$, divided by $h^{m+n}r$, is the exact expression
$$
r\{f,g\}+f\{r,g\}-g\{r,f\}+m f A_h(g)-n g A_h(f).
$$
Reducing this mod $h$ gives the associated graded jet bracket. When $r=h$, it specializes to $(m+1)f\{h,g\}-(n+1)g\{h,f\}$ mod $h$, including at the singular point. These are formal fixed-divisor statements, not polynomial existence or invertibility results for the planar Jacobian conjecture.

## Exact replay on thick coordinate crossings

Expected: 6,400 filtration checks, 6,400 bracket checks and 96 checks that the radical correction can be strictly less than a full extra copy of $h$.

```js
function B(a,b,c,d){return BigInt(b*c-a*d)}
let gradients=0,brackets=0,sharp=0;
for(let a=1;a<=5;a++)for(let b=1;b<=5;b++)for(let m=1;m<=4;m++){
  const A=m*a+1,C=m*b+1;
  for(let u=0;u<=3;u++)for(let v=0;v<=3;v++){
    // D_H of h^q x^u y^v, H=x^A y^C.
    for(let q=0;q<=3;q++){
      const i=q*a+u,j=q*b+v;
      const coeff=B(A,C,i,j);
      if(coeff && (A+i-1<(q+m)*a||C+j-1<(q+m)*b))throw Error("order");
      gradients++;
    }
    for(let n=1;n<=4;n++){
      const i=n*a+1+u,j=n*b+1+v;
      const raw=B(A,C,i,j);
      const d=BigInt(u+1)*BigInt(b)-BigInt(v+1)*BigInt(a);
      const other=BigInt(b-a);
      const want=BigInt(u-v)+BigInt(m)*d-BigInt(n)*other;
      if(raw!==want)throw Error("graded coefficient");
      brackets++;
    }
  }
  if(a>1||b>1){
    if(A>=(m+1)*a&&C>=(m+1)*b)throw Error("not sharp");
    sharp++;
  }
}
console.log({gradients,brackets,sharp});
```
