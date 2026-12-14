# Prime factors give near-linear actual port-conflict matchings

For **every fixed positive integer center C** and every η>0, the physical port-conflict graph through root M contains a matching of size ≫_{C,η} M^(1−η). In particular the minimum height of an induced r-ray subdivided star with center C obeys

```
H_C(r) ≥ r² + c_{C,η} r^(2−η)
```

for sufficiently large r, with c_{C,η}>0 (it suffices to take 0<η<1). This strengthens the earlier [quadratic-family matching](https://github.com/eliottcassidy2000/math/blob/cc4ae6c4adb03b5dc6043e2637edf95af2c6d520/research/square_sum_port_conflicts_linear_rigidity_quadratic_families_20261214.md), also at nonsquare 2C such as center 23. It is not a proof that the leading coefficient at 23 exceeds 1, and it is not uniform in moving centers.

## Keep one prime factor, then match in the physical window

Set X=floor(M/21). Take primes d∈(X/10,X/8] that are 1 mod 8C. Quadratic reciprocity guarantees that 2C is a nonzero square mod d once X is large, and the prime number theorem in a fixed progression supplies ≫_C X/log X such primes. For each prime pick an odd root a∈[X,2X] of a²≡2C mod d. This is possible because fixing odd parity costs only a factor 2 in the period and 2d<X. Define
```
b = (a²−2C−d²)/(2d),     z=b+d.
```
The numerator is divisible by 2d, since a,d are odd. For large X, 2X<b<21X: the lower bound uses a≥X and d≤X/8, while the upper bound uses a≤2X and d>X/10. Thus the two root ranges are disjoint and both port labels are positive. Exactly a²+b²−z²=2C.

Each a is chosen by at most two of the primes when X is sufficiently large: three distinct primes >X/10 would have product greater than a²−2C. Hence by keeping one edge at every used a we retain ≫_C X/log X edges with distinct left endpoints. At a fixed right endpoint b, distinct a determine distinct positive divisors z−a of b²−2C; the other factor fixes z+a and hence a. The fiber has size at most τ(b²−2C)≪_ε M^ε for every ε>0. Taking one edge at each b now gives the asserted matching, with the tiny power loss absorbing the logarithm.

An independent port bank omits at least one root from each matching edge. For height H, all port roots are ≤M=floor(√(H+C)), so r≤M−cM^(1−η); plugging M≥r into the deficit proves the stated height bound. Extra leaves cannot remove an incompatibility between two already chosen ports.

This is an archimedean lower bound complementary to the [exact congruence palette at center 23](https://github.com/eliottcassidy2000/math/blob/032027b89df05fbaa7bea078a99ff4d42a8bb9dc/research/square_sum_center23_exact_all_moduli_palette_20261214.md). It uses only split primes in a narrow band; a linear matching would need to control composite divisors and repeated right endpoints. The balanced divisor (dasymp a) sits precisely outside the uniform range in [Ford–Qian, Theorem 1 and Corollary 2](https://www.ford126.web.illinois.edu/wwwpapers/HFxyz.pdf), so that theorem does not supply a linear matching here.

## Exact incidence check

The finite replay admits every prime with the necessary square root, not only the subprogression used in the asymptotic proof.

```js
function match(C,X){
 const A=new Set(),B=new Set(),E=[];
 const ok=n=>{for(let p=2;p*p<=n;p++)if(n%p===0)return false;return n>1;};
 for(let d=Math.floor(X/10)+1;8*d<=X;d++)if(ok(d)){
  for(let u=0;u<d;u++)if((u*u-2*C)%d===0){
   let a=X+((u-X)%d+d)%d;if(a%2===0)a+=d;
   for(;a<=2*X;a+=2*d){
    let b=(a*a-2*C-d*d)/(2*d),z=b+d;
    if(!Number.isInteger(b)||b<=2*X||b>21*X||a*a+b*b-z*z!==2*C)throw Error([C,X,a,b,z]);
    if(!A.has(a)&&!B.has(b)){A.add(a);B.add(b);E.push([a,b,z]);}
   }
  }
 }
 return E.length;
}
const r=[[23,10000],[23,20000],[23,50000],[2,10000],[11,10000]].map(([c,x])=>[c,x,match(c,x)]);
console.log(r);

```
