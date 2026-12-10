# Exact modular summand counts for the five Platonic number sequences

The least number of summands that covers residues modulo **every** positive modulus is
\[
\boxed{(2,4,2,2,2)}
\]
for tetrahedral, cubic, octahedral, icosahedral, and dodecahedral numbers, respectively. The four non-cube sequences may also be mixed freely: **one term from each of any chosen pair of these families** covers every modulus. This sharpens [the ternary tetrahedral local result](https://github.com/eliottcassidy2000/math/commit/a2195afef8d952724e9aca95c241e797c17dd0c9) at the level of congruences only; it does not bound the number of nonnegative summands needed for equality over the integers.

## The collision conic and the exact image size

Over \(\mathbb F_p\), \(p\ge5\), let \(g(x)=x^3+ax\) with \(a\ne0\). Its unequal-input collisions are the off-diagonal points on
\[
x^2+xy+y^2=-a.
\]
The conic has \(p-\chi_p(-3)\) points: after multiplying by four it is a split product equation if \(-3\) is square, and otherwise is a nonzero quadratic-field norm with fiber size \(p+1\). Its diagonal has \(d\) points, the roots of \(3x^2+a=0\). There are exactly \(d\) two-root value fibers: each critical point \(r\) shares its value with the distinct point \(-2r\). All other nontrivial fibers contain either one or three points, since a separable cubic with two roots also has a third.

Thus if \(b_3\) denotes the number of three-root fibers, \(6b_3+2d=p-\chi_p(-3)-d\), and
\[
|g(\mathbb F_p)|=p-d-2b_3=\frac{2p+\chi_p(-3)}3.
\]
This is larger than \(p/2\). Two such value sets, even scaled or translated independently, sum to all of \(\mathbb F_p\): the first set meets every translate of the negative of the second. There are in fact at least \((p+2\chi_p(-3))/3\) choices of the first value for each target when both are nondegenerate cubics. Every value has a smooth input because \(g'(-2r)=-3a\ne0\) at the partner of any critical input. Consequently each of those choices gives a smooth modular solution and lifts to every \(p\)-power.

Apply this to
\[
 T_m=\frac{m(m+1)(m+2)}6,\quad O_m=\frac{2m^3+m}3,\quad
 I_m=\frac{m(5m^2-5m+2)}2,\quad D_m=\frac{m(9m^2-9m+2)}2.
\]
For \(T\), use \(x=m+1\); \(O\) is already depressed. For \(I,D\), use \(y=m-1/3\), giving \((5/2)y^3+y/6+4/27\) and \((9/2)y^3-y/2\). The leading and linear terms are nonzero at every relevant odd prime except \(I\) at 5, where its original polynomial is just the invertible map \(m\mapsto m\) modulo 5. It too supplies smooth solutions.

## Charts at two and three

* For \(T\), the even chart of \(x=m+1\) is \((4u^3-u)/3\) at 2, bijective. At 3, substituting \(x=r+3u\) gives a bijection on every residue chart, with constant nonzero slope modulo 3 and higher terms divisible by 3.
* For \(O\), the polynomial modulo 2 is \(m\) with odd derivative. At 3 the chart \(m=r+3u\) has slope \(6r^2+1\) and higher terms divisible by 3, hence also bijective.
* For \(m(km^2-km+2)/2\) with \(k=5,9\), the odd chart \(m=2u+1\) becomes \((2u+1)(2ku^2+ku+1)\), bijective at 2. At 3, \(D\) is \(m\) with unit derivative. For \(I\), the input classes 0 and 1 give outputs 0 and 1 with unit derivative. Any target modulo 3 is a sum of two of these outputs, and adjusting one input lifts it. If the other family is different, it already has a bijective chart.
* CRT combines the chosen input residues; use one extra input digit where an integer-valued formula divides by 2 or 3. Input representatives can always be nonnegative. One term does not suffice: \(T,O,D\) each miss a residue modulo 5 by the image formula; \(I\) misses 2 modulo 3.

At 2 the full single-term law of \(T,I,D\) is \((H+H_4)/2\), for normalized Haar measures on \(\mathbb Z_2\) and \(4\mathbb Z_2\). For \(T\) this is the earlier local law. For \(I,D\), the even index chart is \(2u(2ku^2-ku+1)\). On each parity of \(u\), divide by 4; the resulting polynomial in the next digit has odd derivative and reduces to an affine bijection. The sum of any two of these families thus has density \(3/4+\mathbf1_{4\mid n}\) at 2. If one summand is \(O\), the two-term law is Haar.

## Why cubes need four

A cube is 0 or ±1 modulo 9, so three cubes miss ±4. Four cover modulo 9, with at least one sign nonzero even for target 0 (use +1 and −1). Each unit sign lifts to every target in the corresponding ±1 modulo 9 class: for \(r=\pm1\), the function \(((r+3u)^3-r^3)/9=u+3ru^2+3u^3\) is a bijection of \(\mathbb Z_3\). At 2, odd units cube bijectively, and an even target is a sum of two odds. At \(p\ge5\), either cubing is bijective or its image has \((p+2)/3\) elements; the prime-field sumset bound gives coverage by three, with a unit input for nonzero targets and with a cancelling unit pair for target zero. Lifting and CRT give four for all moduli. This completes the local classification.

## Finite replay

Check the binary mixed-family laws at small prime powers and the exact depressed-cubic image-size formula independently. The finite checks are not used for the lifting argument.
```js
const T=n=>n*(n+1)*(n+2)/6, O=n=>(2*n**3+n)/3;
const I=n=>n*(5*n*n-5*n+2)/2, D=n=>n*(9*n*n-9*n+2)/2;
const F=[T,O,I,D], mod=(x,m)=>(x%m+m)%m;
let controls=0;
for(const m of [2,4,8,16,32,3,9,27,81,5,25,125,7,49,343,6,12,36,100,210]){
 const v=F.map(f=>[...new Set(Array.from({length:6*m},(_,i)=>mod(f(i),m)))]);
 for(let i=0;i<4;i++)for(let j=i;j<4;j++){
  const sums=new Set();for(const x of v[i])for(const y of v[j])sums.add((x+y)%m);
  if(sums.size!==m)throw Error([m,i,j,sums.size]);
  controls++;
 }
 let u=new Set([0]), c=Array.from({length:m},(_,n)=>mod(n**3,m));
 for(let i=0;i<4;i++){const next=new Set();for(const x of u)for(const y of c)next.add((x+y)%m);u=next;}
 if(u.size!==m)throw Error(["cubes",m]); controls++;
}
for(const p of [5,7,11,13,17,19,23,29,31]){
 const chi=Array.from({length:p},(_,i)=>i*i%p).includes(p-3)?1:-1;
 for(let a=1;a<p;a++){
  const vals=new Set(Array.from({length:p},(_,i)=>mod(i**3+a*i,p)));
  if(vals.size!==(2*p+chi)/3)throw Error([p,a,vals.size]);
  controls++;
 }
}
console.log(controls+" exact image and coverage checks");
```
