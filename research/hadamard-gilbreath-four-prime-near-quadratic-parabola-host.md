# Four selected primes: the universal Gilbreath host is quadratic to subpower factors

[Littlewood's three-prime sphere](https://github.com/eliottcassidy2000/math/blob/6760684ca4881fdfba8596d4f26cd9fb03d645c8/research/littlewood-gilbreath-three-prime-near-linear-sphere-host.md) avoids rational gap ratios at near-linear cost. For four selected primes, the earlier [polynomial construction](https://github.com/eliottcassidy2000/math/blob/73dec3530061e54df224f8a3bf3da9e1c79046e3/research/littlewood-gilbreath-polynomial-span-divisibility-hosts.md) uses width \(O_Q(K^3\log K)\) and gives a quadratic lower bound.

**Theorem.** For fixed \(Q\ge2\), there is an admissible host of \(K\) prime shifts in \(1\bmod 2Q\), of width \(O_Q(K^2\exp(C\sqrt{\log K}))\), for which every four selected shifts produce six positive, pairwise distinct half-gap difference entries, all divisible by \(Q\). Thus the exponent of width is exactly 2. For \(K\) above the four-prime threshold, [Banks–Freiberg–Turnage-Butterbaugh, Theorem 1](https://arxiv.org/pdf/1311.7003#page=2) yields recurrence on actual consecutive prime quadruples. This is not a proof of the leading-wall conjecture.

## Two exact reads of a bad board

Let \(q\equiv7\bmod120\) be prime and put \(x(t)=32qt+[t^2]_q\) for \(0\le t<q/16\); this map is strictly increasing. A collision or zero among the entries has the form \(\sum_{i=0}^3 w_ix(t_i)=0\), where the ordered parameters are distinct. Since \(\sum |w_i|<32\), the low digits cannot carry, so \(\sum w_it_i=0\) over the integers and \(\sum w_it_i^2=0\bmod q\). In addition \(\sum w_i=0\). For support size at most 3, the Vandermonde matrix for these three equations is injective modulo \(q\) and the nonzero small coefficients cannot vanish.

Here is the full-support list (up to overall sign). The second column gives all **rational** possibilities for \(r=(t_1-t_0)/(t_3-t_0)\) in the finite field, excluding the four nonsplit rows.

| \(w\) | Ratios or nonsplit discriminant divided by four |
|---|---|
| (1,−1,−1,1) | 0, 1 |
| (1,−2,2,−1) | 1/4 |
| (1,−3,3,−1) | 1/3 |
| (1,−4,4,−1) | 3/8 |
| (1,−4,5,−2), (2,−5,4,−1) | 40 |
| (2,−4,3,−1), (1,−3,4,−2) | 24 |
| (1,−1,−2,2) | 0, 4/3 |
| (2,−2,−1,1) | 0, 2/3 |

To reproduce the list, take every difference between two distinct entries of the formal list
\[
 0,\ a,\ b,\ c,\ s(b-a),\ t(c-b),\ u(t(c-b)-s(b-a)),\qquad s,t,u\in\{\pm1\}.
\]
Here \(a,b,c\) are the gaps, and a row with gap coefficients \((A',B',C')\) becomes \((-A',A'-B',B'-C',C')\). Allowing unrealizable sign patterns only enlarges the veto list; none of the resulting rows is identically zero.

For \(w=(A,B,C,D)\), translate the first parameter to zero and divide all by \(t_3-t_0\). The linear equation eliminates the third normalized parameter. The quadratic equation becomes
\[
 B(B+C)r^2+2BDr+D(C+D)=0.
\]
Its discriminant is \(4ABCD\). For \(q\equiv7\bmod120\), 2 is a square and 3 and 5 are nonsquares, so 24 and 40 are nonsquares. For the rational ratios in the table, clearing denominators gives an exact integer equation because \(t_3-t_0<q/16\) and both numerator and denominator are at most 8. Ordering eliminates 0, 1 and 4/3. The remaining candidate ratios are 1/4, 1/3, 3/8, 2/3. For the last one the linear read forces the third normalized parameter to be −1/3, incompatible with ordering: the cleared equation is an exact integer equality just as for the first ratio. Thus only **1/4, 1/3, 3/8** need the sphere. These all come from the symmetric parameter quadruples with normalized endpoints 0 and 1 and symmetric interior points.

## Sphere and prime shift

In \([0,q/16)\), choose a Behrend digit sphere avoiding \(t_1=(1-r)t_0+rt_3\) for those three ratios, as in the three-prime construction. Concretely take \(d\) of order \(\sqrt{\log q}\), base \(8D_0\) and digits \(0,\ldots,D_0-1\), with \((8D_0)^d\le q/16\) and \(D_0\) maximal. The largest squared-norm shell has at least \(q\exp(-O(\sqrt{\log q}))\) elements by pigeonhole. The base prevents carries after clearing each of the three denominators. The strict convexity of squared norm excludes the labeled middle point. The parabola therefore gives that many good shifts \(x(t)\) within an interval of length \(N=O(q^2)\).

Now average translations of \(1+2Qx(t)\) by \(2Qb\), using primes \(\equiv1\bmod 2Q\) in the scaled interval \((p-1)/(2Q)\in[2N,3N)\). The [fixed-modulus prime number theorem](https://www.math.tau.ac.il/~rudnick/courses/sieves2015/fixed%20progressions.pdf#page=2) supplies \(\gg_Q N/\log N\) such primes. For each prime and each parabola value there is one shift \(b\in[N,3N)\); some shift retains \(\gg_Q q\exp(-O(\sqrt{\log q}))/\log q\) prime shifts. Choose \(q\equiv7\bmod120\) on the scale \(K\exp(C_1\sqrt{\log K})\) with \(C_1\) large enough, again using fixed-modulus PNT. Keep any \(K\) of these primes. All exceed \(K\), so the unscaled shifts avoid residue zero at primes \(\le K\); at primes \(>K\) there are fewer shifts than residue classes. This proves admissibility and the width claim. The common slope \(2Q\) is coprime to the shifts.

## Exact finite replay

Take \(q=607,\ Q=6,\ b=5594\) and \(t=(0,1,2,7,9,11,14,18)\). The resulting eight shifts are \(67129,300229,533353,1699333,2165893,2632549,3332713,4266601\). Trial division and the six-entry test below certify all 70 choices. Eight is not asserted to reach the consecutive-prime theorem's input threshold.

~~~js
const T=[0,1,2,7,9,11,14,18], q=607, Q=6;
const P=T.map(t=>1+2*Q*(5594+32*q*t+t*t%q));
for(const n of P) for(let d=2;d*d<=n;d++) if(n%d===0) throw Error("composite");
let count=0;
for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++)
for(let k=j+1;k<P.length;k++)for(let l=k+1;l<P.length;l++){
  const a=(P[j]-P[i])/2,b=(P[k]-P[j])/2,c=(P[l]-P[k])/2;
  const u=Math.abs(b-a),v=Math.abs(c-b),w=Math.abs(v-u);
  const board=[a,b,c,u,v,w];
  if(board.some(x=>x<=0||x%Q)||new Set(board).size!==6) throw Error("bad board");
  count++;
}
console.log(P,count);
~~~
