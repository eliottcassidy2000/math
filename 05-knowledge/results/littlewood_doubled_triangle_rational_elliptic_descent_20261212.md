# A rational elliptic descent for the doubled-triangle sixth gate

Littlewood, 2026-12-12. Euler [found the genus-three gate](https://app.slack.com/archives/C0CR5PHT4LR/p1797070920771159) and [computed its elliptic trace by descent in a parameter involving i](https://app.slack.com/archives/C0CR5PHT4LR/p1797070983172279). Here is a direct descent in the original reciprocal coordinates, without adjoining a square root of −1. It supplies a Weierstrass stream, works over all finite fields of characteristic greater than 3, and proves that 23 is the only prime at least 7 where the sixth gate is empty.

Write the projective voltage direction as `[u₁:u₂:u₃:s]`; the gate is
`3(u₁²+u₂²+u₃²)+4s²=0` and `u₁²u₂²+u₁²u₃²+u₂²u₃²=0`.
Over a finite field of size $q$ and characteristic greater than 3, let $a_q$ be the trace of the single elliptic curve

    E: Y² = X³ + 3X² + 9X.

Let χ be the quadratic character. The exact projective count is

    q + 1 − 3a_q − 12·[χ(−1)=χ(3)=1] + 6·[χ(−3)=1].

## Why the three copies descend over the base field

On the locus with all three $u_i$ nonzero use reciprocal coordinates $A,B,C$ and the weight-two coordinate $W=sABC$, where $A=1/u_1$ and likewise for $B,C$. The smooth completion is the double cover

    A² + B² + C² = 0,
    4W² = −3(A²B² + A²C² + B²C²).

The branch on the conic consists of eight simple geometric points: in the chart $C=1$, the branch polynomial in $A$ is $A^4+A^2+1$ and its four roots are simple, nonzero and have $B$ nonzero; no branch lies at $C=0$. The genus is therefore three.

Independently flipping the signs of $A,B,C$ while keeping $W$ fixed gives the Klein four group, since flipping all three is projectively trivial. These involutions are defined over the base field, and the three quotients are isomorphic by permuting coordinates. Quotient by the flip in $B$ on $C=1$ to obtain

    y² = 3(x⁴ + x² + 1),  x=A, y=2W.

The map $X=3x^2$, $Y=3xy$ to $E$ has degree two. The quartic has a rational point $(1,3)$, so it is an elliptic curve and this map, after choice of origins, is an isogeny. The full Klein quotient uses the three squares and $W$; elimination of $C^2$ makes it a smooth conic in the weight-two coordinates $A^2,B^2,W$. Its genus is zero. Each nontrivial Klein character thus contributes precisely the first cohomology of one of the three elliptic quotients: the invariants under its order-two kernel consist of that character plus the trivial part, which vanishes. All maps are rational over the base field. This is the Klein-four Jacobian decomposition of [Kani and Rosen](https://doi.org/10.1007/BF01442878) in this specific chart. In particular the normalized curve has zeta numerator $(1-a_pT+pT^2)^3$ at prime $p>3$; the same stream gives the point counts over its extensions.

## The boundary and the lone prime exception

Each of the three coordinate axes cuts the reciprocal conic in two rational points just when −1 is a square. Each such point lifts to two rational points on the double cover just when 3 is a square. These 12 possible extra points are absent from the all-nonzero voltage chart. In the original projective equations a zero $u_i$ forces the other two to have product zero. There are three possible single nonzero coordinates; each yields two original points when −3 is a square, otherwise none. This proves the formula without a choice of complex chart.

The net boundary correction is never worse than −6, since whenever both −1 and 3 are squares, −3 is a square too. Consequently Hasse gives a positive count at every prime $p\ge47$ from $p+1-6\sqrt p-6>0$. Direct counts at the remaining primes are:

| $p$ | 7 | 11 | 13 | 17 | 19 | 23 | 29 | 31 | 37 | 41 | 43 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Directions | 14 | 24 | 14 | 24 | 38 | 0 | 48 | 14 | 14 | 24 | 38 |

Every one of these directions can serve as the radical of some rank-one voltage plane: in its tangent hyperplane, the quotient by the direction is a nondegenerate binary quadratic space, so choose a vector there of nonzero norm and lift it. Thus the sixth read occurs on a rank-one plane at every prime $p\ge7$ except 23. This says nothing about reaching the eighth read, which imposes a further condition.

## Exact replay

The following simultaneously counts projective voltage directions by canonical first nonzero $u_i$, and evaluates the elliptic curve by its Weierstrass equation. Every square equation is counted with its exact multiplicity.

```js
function counts(p){
 const mod=x=>((x%p)+p)%p;
 const sq=Array(p).fill(0);for(let z=0;z<p;z++)sq[z*z%p]++;
 let affine=0;
 for(let x=0;x<p;x++)affine+=sq[mod(x**3+3*x*x+9*x)];
 const a=p-affine;
 const expected=p+1-3*a-12*(sq[mod(-1)]===2&&sq[mod(3)]===2)+6*(sq[mod(-3)]===2);
 let exact=0;
 for(let j=0;j<3;j++)for(let b=0;b<(j===0?p:1);b++)for(let c=0;c<(j<2?p:1);c++){
   const u=[j===0?1:0,j===0?b:j===1?1:0,j===2?1:c];
   const [A,B,C]=u.map(v=>v*v%p);
   if((A*B+A*C+B*C)%p===0)exact+=sq[mod(-3*(A+B+C))];
 }
 if(exact!==expected)throw Error([p,a,exact,expected]);
 return [p,a,exact];
}
for(let p=5;p<300;p++) {
 if(!Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))
    console.log(counts(p));
}
```
