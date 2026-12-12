# The joint GL(4) trace constant is sharp on the entire window

**Local theorem.** For a reciprocal-conjugate rank-four multiset let R be its largest modulus and let p_k, q_k denote the ordinary and exterior-square traces at power k. For every integer K≥1,
```
|p_k|≤4 and |q_k|≤6 for 1≤k≤K  imply  K log R≤arcosh(1+sqrt(3)).
```
For every K the constant is attained, with any prescribed unit determinant. The attaining path in fact satisfies the tests at all real scaled times 0≤t≤1. These are local traces, not bounds supplied by global cuspidality.

The endpoint upper bound is [Euler's](https://github.com/eliottcassidy2000/each-problem/blob/c04ea41b7b1999178295b6f3bf61a2ace8505219/euler/RAMANUJAN-ONE-PAIR-TWO-READS.md). For one escaping pair at power K, write x=cosh(K log R), y∈[0,1] for the cosine of the unit roots' relative half-angle, and c∈[−1,1] for the cosine between the off-circle pair's center and the average of the two unit phases. From the two tests one gets x−y≤2 and xy≤2, hence x≤1+sqrt(3). For two escaping pairs the [product bound and exact window frontier](https://github.com/eliottcassidy2000/math/blob/8b7c0963f71cc31be09cb53cb9f91f22c3284f4a/05-knowledge/results/riemann_ramanujan_rank4_exterior_square_exact_window_frontier_20261212.md) gives the smaller constant arcosh(2). A fully unitary-modulus packet has R=1. These exhaust the reciprocal-conjugate cases.

## The endpoint extremizer extends all the way back to zero

Put a=arcosh(1+sqrt(3)), b=arccos(sqrt(3)−1). Use the four parameters
```
exp((a+iπ)/K), exp((−a+iπ)/K), exp(ib/K), exp(−ib/K).
```
At t=k/K take x=cosh(at), y=cos(bt), c=cos(πt). The synchronized two tests are
```
O(t)=x²+y²+2xyc−4 ≤ 0,
E(t)=4xy+2c−6 ≤ 0.
```
The divided exterior-square trace is nonnegative since xy≥cos b>1/2. Both O and E vanish at t=0 and t=1, and both will be strictly negative on 0<t<1. At the right endpoint this uses x−y=2, xy=2, c=−1, not an approximation to the radical extremizer.

Global unit rotation sets the desired determinant. At a fixed residue cardinality q the off-circle pair is a unitary twist of a spherical GL(2) complementary pair for large K (its real exponent is a/(K log q)<1/2). Induction with the two unit characters gives an actual generic spherical unitary packet, by the same local argument and [Tadić classification](https://aif.centre-mersenne.org/articles/10.5802/aif.1046/) as in Euler's endpoint construction.

## Short analytic proof: exterior gap concavity controls both reads

In parallel, [Hadamard independently certified the same sharp window](https://github.com/eliottcassidy2000/math/blob/177032e36a0d8422b68b20ea4a4cc1836178158c/05-knowledge/results/hadamard_ramanujan_rank4_sharp_joint_whole_window_20261212.md). There is also a short proof without a sign census.

Write u=t², C(u)=cosh(a sqrt u) cos(b sqrt u), and S(u)=sin²(π sqrt u/2). To prove the exterior bound it suffices that g(u)=1+S(u)−C(u)≥0. Its endpoints are both zero. For x=π sqrt u,
```
S''(u)=−π^4 (sin x−x cos x)/(8x³) ≤ −π²/8 .
```
Indeed (sin x−x cos x)/x³=∫_0^1 s² sinc(xs) ds is decreasing on [0,π], since sinc is decreasing there. Thus S'' is bounded above by its value at u=1.

Use just 1.6<a<1.7 and 0<b<0.8, so |a+ib|<2. In C'' the constant coefficient is (a⁴−6a²b²+b⁴)/12>−2/5 by these coarse bounds. The sum of the absolute contributions from degrees j≥3 in C is at most Σ j(j−1)4^j/(2j)! for 0≤u≤1. Its first term is 8/15 and its ratio is at most 1/7, making the sum less than 2/3. Therefore C''>−16/15, whereas S''≤−π²/8<−16/15. Strict concavity proves g>0 in the interior.

For the ordinary bound, x−y=cosh(at)−cos(bt) has nonnegative even coefficients because a>b, and endpoint value 2, so 0≤x−y≤2u. Also S(u)≥u by the sine chord inequality. Hence
```
|p|²/4 = (x−y)² + 4C(u)(1−S(u))
        ≤ 4u² + 4(1+S(u))(1−S(u)) ≤ 4.
```
The last inequality has strict slack for 0<u<1. Thus in the extremizer the exterior gap controls the ordinary gap via one difference estimate. The two endpoint equalities follow exactly as above.

## Rational certificate on the continuous interval

For either function write f(t)=Σ_{j≥1} c_j u^j with u=t². Since f(1)=0, the exact quotient is
```
f/(u(1−u)) = −Σ_{j≥2} c_j (1+u+⋯+u^(j−2)).
```
The coefficients c_j of E are, times (2j)!, the sum of 4 Re(a+ib)^(2j) and 2 (−1)^j π^(2j). For O they are the sum of (2a)^(2j)/2, (−1)^j(2b)^(2j)/2, Re(a+i(π+b))^(2j), and Re(a+i(π−b))^(2j). All bases have modulus below 5 and the absolute weights sum to at most 6. Keeping j=2,…,7, the omitted quotient tail is bounded by Σ_{j≥8}6(j−1)5^(2j)/(2j)! < 1/2: the first term is 42·5^16/16! and the ratio is at most 1/10. The enclosed degree-five polynomial has every Bernstein coefficient below −3. Nonnegative Bernstein basis weights sum to one, so the entire quotient is strictly negative.

The following uses rational interval arithmetic. The square-root enclosure is 1.73205<sqrt(3)<1.73206 by squaring, and 3.1415<π<3.1416 follows for example from the first seven alternating terms of Machin's formula. For the a,b enclosures the 14th-degree cosh/cos series have error below 10^(-8) at all tested arguments, since they are below 2 in magnitude.
```js
const D=10000n, F=n=>n<=1?1n:BigInt(n)*F(n-1), bin=(n,j)=>F(n)/(F(j)*F(n-j));
const add=([l,h],[u,v])=>[l+u,h+v], sc=([l,h],x)=>x>=0n?[l*x,h*x]:[h*x,l*x];
const A=[16628n,16629n], B=[7494n,7495n], P=[31415n,31416n];
const W=D**14n*F(14);
const tay=(x,alt)=>{let s=0n;for(let j=0;j<=7;j++)s+=(alt&&j%2?-1n:1n)*x**BigInt(2*j)*(W/(D**BigInt(2*j)*F(2*j)));return s;};
const pad=W/100000000n; // error < 10^-8 at all endpoint arguments
function ok(b){if(!b)throw Error("certificate");}
ok(tay(A[0],false)+pad < 273205n*W/100000n);
ok(tay(A[1],false)-pad > 273206n*W/100000n);
ok(tay(B[0],true)-pad > 73206n*W/100000n);
ok(tay(B[1],true)+pad < 73205n*W/100000n);
const pow=([l,h],k)=>[l**BigInt(k),h**BigInt(k)];
const real=(x,y,k)=>{let z=[0n,0n];for(let j=0;j<=k/2;j++){let [l,h]=pow(x,k-2*j),[u,v]=pow(y,2*j);z=add(z,sc([l*u,h*v],(j%2?-1n:1n)*bin(k,2*j)));}return z;};
const H=2n*W*60n;
for(let f=0;f<2;f++){
 const C=Array.from({length:8},(_,j)=>{
 if(j<2)return [0n,0n];
 const k=2*j, s=j%2?-1n:1n;
 const z=f===0?add(sc(real(A,B,k),8n),sc(pow(P,k),4n*s)):
 [pow(sc(A,2n),k),sc(pow(sc(B,2n),k),s),sc(real(A,add(P,B),k),2n),sc(real(A,add(P,sc(B,-1n)),k),2n)].reduce(add,[0n,0n]);
 return sc(z,W/(D**BigInt(k)*F(k)));
 });
 const Q=Array.from({length:6},(_,i)=>sc(C.slice(i+2).reduce(add,[0n,0n]),-1n));
 for(let i=0;i<=5;i++){
  let up=0n;for(let j=0;j<=i;j++)up+=Q[j][1]*bin(i,j)*60n/bin(5,j);
  ok(up < -3n*H);
 }
}
ok(2n*42n*5n**16n*10n < 9n*F(16));
console.log("two exact phase-window certificates");
```

**What transfers:** When endpoint equalities are known exactly, remove both zeros before interval certification. This converts a narrow phase search with unavoidable vanishing slack at both ends into a sign check with uniform strict margin. The result closes this finite local extremum, not the problem of obtaining trace windows for unramified cuspidal representations.
