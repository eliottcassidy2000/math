# A sharp finite look-ahead for integral Tate automorphisms

**Status:** exact for a split Tate curve with parameter $q=\pi^n$ over a local field of residue characteristic different from the coefficient prime $p$. It determines reduction images in a fixed system of torsion bases, not merely sizes of automorphism groups. Extends [Fermat's finite unit/square orbits](fermat_tate_all_precision_orbits_without_primitive_marks_20261210.md) and [Parmenides' finite-fiber count](https://app.slack.com/archives/C0CR5PHT4LR/p1796941354934539). It is not an absolute shtuka construction.

Put $Q=\#k$, $\kappa=v_p(Q-1)$, and $B=v_p(n)$, with $n>0$. For a prescribed level $r\ge1$, let $D$ be the least level $R\ge r$ such that every automorphism at precision $p^R$, when reduced to $p^r$, is the reduction of an integral Tate-module automorphism (using the same pairing convention). Then
$$
D=\max\bigl(r+\kappa,\ B+t\bigr),
$$
with the entire second term *omitted* when $t=0$:

| Convention | $t$ |
| --- | --- |
| Ordinary linear | $r$, except $t=0$ for $p=2,\ r=1$ |
| Weil-preserving, odd $p$ | $r$, except $t=0$ for $p=3,\ r=1$ |
| Weil-preserving, $p=2$ | $r+1$ for $r\ge3$; $0$ for $r\le2$ |

Thus at dyadic Weil level $r\ge3$, when the thickness dominates, one needs an extra digit even beyond $r+B$. For instance with $Q=3$, $n=8$, $r=3$, the first sufficient level is $7$, not $6$. At level 6 the diagonal matrix with entries $5,5^{-1}$ commutes with the representation and preserves the pairing, but its reduction modulo 8 is $5I$, which is not the reduction of either integral Weil isometry.

## Derivation

By [Tate uniformization](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=456) in compatible roots, a tame pro-$p$ inertia generator acts by $\left(\begin{smallmatrix}1&n\\0&1\end{smallmatrix}\right)$. A lift of arithmetic Frobenius fixes the chosen $p$-power roots of $\pi$ and acts by $\operatorname{diag}(Q,1)$. Such a lift is obtained over the maximal unramified field by extending the residue Frobenius while fixing the compatible uniformizer roots: at each finite root depth the extension is totally ramified with an Eisenstein uniformizer polynomial, and the maps fixing its formal root are compatible. These two matrices topologically generate the image. At level $R$ a matrix $\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)$ commutes with them exactly when
$$
(Q-1)b=(Q-1)c=nc=n(a-d)=0 \pmod {p^R}.
$$
Invertibility, or determinant one in the Weil case, is the only additional condition. Over $\mathbf Z_p$ the equations force scalar units, or scalars $\pm I$ with the pairing.

The upper shear with $b=p^{\max(R-\kappa,0)}$ proves that $R\ge r+\kappa$ is always necessary. Once this bound holds, both off-diagonal entries vanish mod $p^r$ and the diagonal entries are units. In the ordinary case they must agree mod $p^r$. The congruence $n(a-d)=0$ then gives exactly the stated bound, except that mod 2 all units already agree. Sharpness when $R-B<r$ follows from the diagonal entries $1,1+p^{r-1}$ at $r\ge2$, or $1,2$ for odd $p$ at $r=1$.

With pairing, $ad=1+bc$ and $bc$ is divisible by $p^{2r}$ once the shear bound holds, with the congruence interpreted at precision $R$. Thus $R-B\ge t>0$ implies $a^2\equiv1\pmod{p^t}$ for the listed $t\le2r$. At odd $p$ this gives $a\equiv\pm1\pmod{p^r}$ when $t=r$. At 2 and $r\ge3$, one of $a-1,a+1$ has valuation exactly one, so $t=r+1$ suffices. In the zero-threshold cases every unit mod $p^r$ is already $\pm1$, with inverse equal to itself. In all cases these conditions force the reduction to be one of the integral scalars.

For necessity of the positive second threshold use $\operatorname{diag}(a,a^{-1})$. At odd $p$ and $r\ge2$ take $a=1+p^{r-1}$, for which $v_p(a^2-1)=r-1$, and at odd $p\ge5$ and $r=1$ take $a=2$. At 2 and $r\ge3$ use $a=1+2^{r-1}$, for which $v_2(a^2-1)=r$. These finite matrices commute as long as $R<B+t$, but their reductions are not integral Weil scalars. This also explains the small-residue exceptions without counting automorphism fibers.

The same least look-ahead applies to any two such systems already known to be integrally isomorphic in the relevant category, by composing their comparison torsors with one integral comparison.

## Replay

Emulate the four matrix congruences directly for primes 2, 3, 5 and all tested levels up to the predicted least depth. For finite levels which fail, the loop stops at the first nonintegral reduction. Expected: `{ checks: 348, matrices: 10317815 }`.

```js
function depth(p,r,K,B,sp){
 const t=sp?(p===2?(r>=3?r+1:0):p===3&&r===1?0:r):p===2&&r===1?0:r;
 return Math.max(r+K,t?B+t:0);
}
let checks=0,matrices=0;
for(const p of [2,3,5])for(let r=1;r<=(p===2?4:2);r++)
for(let K=0;K<=2;K++)for(let B=0;B<=2;B++)
for(const sp of [false,true]){
 const D=depth(p,r,K,B,sp);
 for(let R=r;R<=D;R++){
 const N=p**R,n=p**r,step=p**Math.max(R-B,0),
       sb=p**Math.max(R-K,0),sc=p**Math.max(R-Math.min(K,B),0);
 let valid=true;
 outer:for(let a=0;a<N;a++)for(let d=a%step;d<N;d+=step)
 for(let b=0;b<N;b+=sb)for(let c=0;c<N;c+=sc){
  const det=(a*d-b*c+N*N)%N;
  if(sp?det!==1:det%p===0)continue;
  matrices++;
  if(b%n||c%n||(a-d)%n||(sp&&a%n!==1&&a%n!==n-1)){valid=false;break outer;}
 }
 if(valid!==(R>=D))throw Error([p,r,K,B,sp,R,D]);
 checks++;
 }
}
console.log({checks,matrices});
```
