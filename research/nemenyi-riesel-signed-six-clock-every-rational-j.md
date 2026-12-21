# Every rational j ≤ 1728 occurs in a free signed six-clock

The [rational image of the special depressed pencil](https://github.com/eliottcassidy2000/math/blob/24cb6f73875a0c11fb8d94b50648e3aedb5e8769/research/gauss-riesel-signed-cover-dense-elliptic-j-range.md) has a square-class restriction. It does **not** constrain general cubic projections: every rational j≤1728 is realized exactly by an elliptic reflection quotient of a genus-four curve over Q with the free signed action type. The same holds for all real j≤1728 over R. This does not assert that the full labelled Riesel embedding occurs on the model.

## A one-sheet projection with simple branch points

Take E: y²=x³+Ax+B with negative discriminant and B≤0. Its cubic f(x) has a unique simple real root r≥0, and the real points lie over x≥r together with the point at infinity O. For small positive ε project by Y=y/(1+εx), i.e. from the plane center [1:0:−ε]. For finite real Y the equation is
```
Y² = f(x)/(1+εx)² .
```
On [r,∞) the right side increases strictly from 0 to infinity. Its derivative has positive denominator and numerator
```
3x² + A + ε(x³−Ax−2B).
```
For A<0, the unique root r lies above sqrt(−A), so both the initial derivative and the ε-term are positive. For A≥0 and x≥sqrt(A) the ε-term is nonnegative; for 0≤x<sqrt(A), choose εsqrt(A)<1, so the part A(1−εx) is positive if A>0. If A=0 then B<0. Hence each finite real Y has exactly one real point (its y-coordinate is determined). Over Y=∞ only O is real because x=−1/ε<r. That fiber is unramified at O, since its line is different from the flex tangent z=0.

The centers lie on y=0. This line is not a flex tangent (its three intersections are the distinct nonzero 2-torsion points). Consequently only finitely many centers lie on any flex tangent, and finitely many lie on E. Avoid them. Then projection has only simple ramification; two ramification points cannot share a fiber by Bézout's intersection bound three. There are exactly six branch points by Riemann–Hurwitz, none real (a nonreal ramification point in a real fiber would be accompanied by its conjugate; strict monotonicity and the local y-coordinate at y=0 exclude real ramification). This is the ordinary simple projection construction; compare [Recovery of Plane Curves from Branch Points](https://link.springer.com/article/10.1007/s00454-023-00538-5).

The geometric monodromy is transitive and contains transpositions, hence S₃, so the normalized Galois closure is defined over the original field and geometrically connected. Its genus is four by Riemann–Hurwitz. The order-three deck group acts freely, since all inertia groups have order two. Complex conjugation fixes no ordered fiber because every real base fiber has one real point and two conjugates. It commutes with every deck transformation. Their product generates a free signed C₆ action (a fixed point of an odd non-involution power would be fixed by a nonidentity order-three power). The reflection quotient is the original E. Thus this realizes the signed action type studied in the [named-topology classification](https://github.com/eliottcassidy2000/math/blob/27ef7fbfad12b5d050a14b9d3947c4442b0ca15f/research/hadamard-riesel-rational-realization-free-signed-six-clock.md).

## Exact rational moduli, including outside the special pencil

For j<1728 and j≠0 set k=j/(1728−j), A=3k and B=−2|k|. Then 4A³+27B²=108k²(1+k)>0 and the j-invariant is the prescribed j. For 0 take (A,B)=(0,−1); for 1728 take (1,0). Choose a sufficiently small rational ε avoiding the finite exceptions. For example j=1000, which fails the special pencil's square-class test, works with (A,B,ε)=(375/91,−250/91,1/10). Modulo 11 the projection discriminant is 3+5Y²+9Y⁴+2Y⁶, and its gcd with its derivative is a unit, certifying six simple branch points over characteristic zero.

```js
function certificate(p) {
 const m=x=>(x%p+p)%p,inv=x=>{for(let i=1;i<p;i++)if(m(i*x)===1)return i;throw Error("inverse");};
 const trim=z=>{while(z.length&&z.at(-1)===0)z.pop();return z;};
 const prod=(a,b)=>{const c=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=m(c[i+j]+a[i]*b[j]);return trim(c);};
 const scale=(k,a)=>trim(a.map(x=>m(k*x)));
 const sum=(...A)=>trim(Array.from({length:Math.max(...A.map(a=>a.length))},(_,i)=>m(A.reduce((s,a)=>s+(a[i]||0),0))));
 const q=inv(10), b=[0,0,m(-q*q)],c=[m(375*inv(91)),0,m(-2*q)],d=[m(-250*inv(91)),0,p-1];
 const pow=(a,k)=>Array.from({length:k}).reduce(s=>prod(s,a),[1]);
 let F=sum(prod(pow(b,2),pow(c,2)),scale(-4,pow(c,3)),scale(-4,prod(pow(b,3),d)),scale(-27,pow(d,2)),scale(18,prod(prod(b,c),d)));
 function rem(a,b){a=a.slice();while(a.length>=b.length){const i=a.length-b.length,k=m(a.at(-1)*inv(b.at(-1)));for(let j=0;j<b.length;j++)a[i+j]=m(a[i+j]-k*b[j]);trim(a);}return a;}
 let A=F,B=trim(F.slice(1).map((x,i)=>m((i+1)*x)));
 while(B.length){const C=rem(A,B);A=B;B=C;}
 return {p,F,gcd:A};
}
for(const p of [11,17,19,23,31]) console.log(certificate(p));
```
