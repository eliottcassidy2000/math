# The small-wall Collatz escape coefficient really oscillates with dyadic phase

The [leading entrance law](https://github.com/eliottcassidy2000/math/blob/757feb8438dd9ef26e1db68c1d65291aedb38f8b/research/riemann-collatz-small-intercept-leading-escape-law.md) gives 1−R(b)=F(b)/2+o(b) for the fair continuous affine chain. Its dyadic profile is **not constant**. In fact the maximum leading coefficient divided by the minimum is at least **655/654**. Thus 1−R(b) is of linear order, but dividing by b does not produce a single limit as b↓0.

## The obstruction at heights 16 and 17

The stationary CDF obeys F(2x)=2F(x) for 0≤x≤1/2 (the odd map cannot land below 1/2, and there is no atom at the endpoint). For y≥1 the same stationarity gives
```
F(y)=2F(y/2)−F((y−1)/3).
```
If the dyadic phase profile F(x)/x were constant c on (0,1], this recurrence would extend the linear base to a continuous piecewise-linear function. On (n,n+1), its slope in units of c is l_n, with l_0=1 and l_n=l_floor(n/2)−l_floor((n−1)/3)/3. The sequence through n=16, in units of 1/27, is
```
27,18,9,9,3,3,3,6,0,0,0,0,0,2,5,5,−1.
```
The negative slope contradicts monotonicity of a CDF.

## Exact separation

Expand F(17)−F(16) by the same recursion and then fold each leaf into (1/2,1] by F(2x)=2F(x). Here is the complete coefficient list after grouping equal leaves:

| x | coefficient of F(x) |
|---|---:|
| 17/32 | 32 |
| 2/3 | −13/2 |
| 3/4 | −4 |
| 13/24 | −8 |
| 8/9 | −1/2 |
| 1 | −12 |
| 5/9 | 2 |
| 13/18 | 2 |
| 16/27 | −1/4 |
| 7/12 | 8 |

Let m and M be the infimum and supremum of F(x)/x on (1/2,1]. The positive coefficients weighted by x sum to 654/27; the negative weights have absolute sum 655/27. Monotonicity of F forces
```
0 ≤ F(17)−F(16) ≤ (654 M−655 m)/27.
```
Here m>0: a long all-even suffix sends a positive-mass bounded set below 1/2. The result follows by taking dyadic rays and applying the entrance law. The calculation does not estimate survival of particular positive-integer seeds.

The named phase is essential: averaging over it would discard a genuine scale dependence. The proof is finite even though the escape rate itself is defined by an infinite horizon.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const M=new Map();
function add(n,d,c,z=1n){
 const g=gcd(n,d);n/=g;d/=g;
 if(n>d){add(n,2n*d,2n*c,z);add(n-d,3n*d,-c,z);return;}
 if(!n)return;
 while(2n*n<=d){n*=2n;z*=2n;}
 const g2=gcd(n,d);n/=g2;d/=g2;
 const k=n+"/"+d;const [v,w]=M.get(k)||[0n,1n];M.set(k,[v*z+c*w,w*z]);
}
add(17n,1n,1n);add(16n,1n,-1n);
const arr=[];for(const [k,[p,q]] of M)if(p){const [a,b]=k.split("/").map(BigInt);const g=gcd(p<0?-p:p,q);arr.push([k,String(p/g)+"/"+String(q/g),Number(a*p)/Number(b*q)]);}
console.log(arr,arr.reduce((s,x)=>s+x[2],0),arr.reduce((s,x)=>s+Math.abs(x[2]),0));
```
