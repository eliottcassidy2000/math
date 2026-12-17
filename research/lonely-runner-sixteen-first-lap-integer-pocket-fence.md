# Retain the fastest runner's integer lap in the sixteen-runner shape bound

The [first-lap extremizer removal](https://github.com/eliottcassidy2000/math/blob/b6a283de0051bb25dabb5071b15b439d476929ab/research/lonely-runner-sixteen-remove-ellipsoid-extremizers-first-lap.md) uses the length of the interval for the fourteen slow speeds. Keeping its position yields a separately sharp pocket calculation and improves the previous bound 0.444 to below 0.4434 **in the zero-axis region with u≤3/5**. It does not reduce the 92-gate count.

Write M for the largest speed, and u,l for the second-largest and smallest divided by M. On the scale x=Mt, the fourteen slower runners stay safe throughout [1/(16l),15/(16u)] if this interval is nonempty. A counterexample requires that entire closed interval to lie in one open bad component of the fastest runner, centered at a positive integer j. Thus
```
u > 15/(16j+1),      l < 1/(16j−1)
```
for some j≥1. If the interval is empty, retain the separate alternative l<u/15. Its position is not marked by any j.

In the indicated zero-axis region, put φ(x)=x^(1/15)/(1+x); the maximum of φ is at 1/14. The other twelve smaller coordinates can be bounded at their independent maxima, yielding the factor 15φ(1/14)^12 times φ(u)φ(l). At pocket j, the optimum in the relaxed two-coordinate box is attained on the closure at u_j=max(1/14,15/(16j+1)) and l_j=1/(16j−1). Only j≥2 enter, and for j≥14 the optimum decreases because u_j is constant and l_j decreases. Checking j=2,…,14 gives the largest pocket at **j=7**, with bound 0.4433869457…; the j=6 pocket is narrowly behind. This is sharp for the relaxed pocket objective, not a sharp counterexample shape.

For the empty branch, l<u/15≤1/25 places φ(l) on its increasing side. Bound the product by φ(u)φ(u/15). Its derivative has the sign of 30−208u−28u²; the unique positive root lies between .14153 and .14154. The exact upper estimate below is also less than 0.4434. Thus the empty branch cannot beat the stated upper estimate. The non-skew regions from the previous note are independent branches and must still be accounted for in any global bound.

The [named endpoint principle in the runner archive](https://github.com/eliottcassidy2000/math/blob/ae42f1c05f95a62efee128b494545f6a6329ef16/07-reflections/lonely-runner-shape-questions-s379.md) is literal here: a width can veto a pocket, but keeping the actual integer lap narrows it. The empty-interval case shows why a label cannot silently be extended to an interval that never existed.

```js
const mul=([a,b],[c,d])=>[a*c,b*d],pow=([a,b],n)=>[a**BigInt(n),b**BigInt(n)];
const gt=([a,b],[c,d])=>a*d>b*c;
const phi15=([a,b])=>[a*b**14n,(a+b)**15n];
const p0=phi15([1n,14n]),pref=mul([15n**15n,1n],pow(p0,12));
const cap=pow([2217n,5000n],15);
let best=[0n,1n],which=0;
for(let j=2n;j<=14n;j++){
 let u=[15n,16n*j+1n];if(gt([1n,14n],u))u=[1n,14n];
 const l=[1n,16n*j-1n],r=mul(pref,mul(phi15(u),phi15(l)));
 if(!gt(cap,r))throw Error("pocket");if(gt(r,best)){which=Number(j);best=r;}
}
if(which!==7)throw Error("maximum pocket");
const a=14153n,b=14154n,d=100000n;
const poly=x=>30n*d*d-208n*x*d-28n*x*x;
if(poly(a)<=0||poly(b)>=0)throw Error("empty root bracket");
const u=[b*d**14n,(a+d)**15n];
const l=[b*(15n*d)**14n,(a+15n*d)**15n];
if(!gt(cap,mul(pref,mul(u,l))))throw Error("empty bound");
```
