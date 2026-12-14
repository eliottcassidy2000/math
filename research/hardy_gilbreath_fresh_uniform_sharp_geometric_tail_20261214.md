# The last shared fold sets a uniform geometric tail, with an exact prefactor

Start from [Lagrange's exact size chain](https://github.com/eliottcassidy2000/math/commit/bfefba8305a89f49d1e45c6e2393c0f6ad7038d1); [Riemann independently identifies the fixed-cap tail exponent](https://github.com/eliottcassidy2000/math/commit/8e7853bf8cfd312dc0c322afa84d50b2df4be473). We strengthen the exponent to uniform nonasymptotic comparison, and compute the exact prefactor. The drivers here are fresh independent uniforms on 0,...,C, C≥2. The entrance is any step-two interval in [0,C] with k adjacent pairs, k≥1.

Let T be the number of folds to a singleton, q=C/(C+1), and H the time to reach exactly two heights. For all integer t≥0,
```
q^t ≤ P(T>t) ≤ A_k q^t ≤ [3k/(k+2)] q^t.
P(T>t) / q^t increases to A_k as t → infinity.
```
The constant A_k is independent of C and of the entrance location. It starts with 1, 3/2, 7/4, 23/12 and increases with k to a finite limit. This is a sharpened finite-box model, not a claim that prime drivers are iid.

**Why the cap disappears.** No fold can merge more than two points to one, so the two-height state is always visited. Once there, the unique midpoint driver is chosen with probability 1/(C+1) at each step. The remaining waiting time G is geometric and independent of H despite possible movement of the two heights. Thus `P(T>t)/q^t = E[q^(-min(t,H))]`. In size k≥2 the wait to decrease is geometric with parameter (2k−1)/(C+1), independent of which interior offset u=1,...,2k−1 caused the decrease (uniform conditional on exit). Its exponential moment at 1/q is (2k−1)/(2k−2). Writing j(u)=k−ceil(min(u,2k−u)/2), the strong Markov property gives the exact recursion
```
A_1 = 1;   A_k = [sum_u A_{j(u)}]/(2k−2).
```
This proves the limit formula and both probability comparisons once the prefactor bound is proved.

**Uniform prefactor.** For k≥10 assume the bound for smaller k. The mean destination J is at most 3k/4 because the sum of the triangular depths min(u,2k−u) is k² and the actual loss rounds up. Concavity of x/(x+2) then bounds
```
A_k ≤ 3 (2k−1)/(2k−2) · (3k/4)/(3k/4+2) ≤ 3k/(k+2).
```
After clearing positive denominators the second inequality is (k−10)/4≥0. The exact first nine values, below, check the remaining cases.

**Monotonicity.** Grouping destination multiplicities, k=2m has weight 3 at m and 4 at larger j<k; k=2m+1 has weight 1 at m and 4 at larger j<k. Subtraction of the two consecutive grouped recurrences gives, for k≥2,
```
2k (A_{k+1}−A_k) = 2A_k−A_floor(k/2)−A_ceil(k/2).
```
Since A_2>A_1, induction gives monotonicity; the uniform comparison gives boundedness.

**Replay.** Exact rational checks through k=150 and independent enumeration of interval distributions at 1,215 cap/entrance/horizon settings. The latter uses actual height sets, not the size transition. The prefactor and sharp exponential rate concern in-box absorption; for large exterior entrances the [renewal travel](https://github.com/eliottcassidy2000/abstract-structures/blob/84150cf0ab4c4ff1e8adff9e062e2672fb249c97/abstract-concepts/gilbreath-random-driver-renewal-and-finite-reset.md) is separate.

```js
function gcd(a,b){return b?gcd(b,a%b):a;}
function f(n,d){const g=gcd(n,d);return [n/g,d/g];}
function add([a,b],[c,d]){return f(a*d+b*c,b*d);}
const A=[null,[1n,1n]];
for(let k=2;k<=150;k++){let v=[0n,1n];for(let u=1;u<2*k;u++)v=add(v,A[k-Math.ceil(Math.min(u,2*k-u)/2)]);
 A[k]=f(v[0],v[1]*BigInt(2*k-2));
 if(A[k][0]*BigInt(k+2)>A[k][1]*BigInt(3*k))throw Error(k);
}
let checked=0;
for(let C=2;C<=18;C++)for(let k=1;2*k<=C;k++){
 let dist=new Map([[Array.from({length:k+1},(_,i)=>2*i).join(),1n]]);
 const q=[BigInt(C),BigInt(C+1)];let power=1n;
 for(let t=1;t<=15;t++){
  const D=new Map();for(const [key,n] of dist){const s=key.split(',').map(Number);
   for(let e=0;e<=C;e++){const a=[...new Set(s.map(h=>Math.abs(h-e)))].sort((a,b)=>a-b);
    if(a.length>1){const x=a.join();D.set(x,(D.get(x)||0n)+n);}
   }}
  dist=D;power*=q[0];const mass=[...D.values()].reduce((a,b)=>a+b,0n);
  if(mass<power||mass*A[k][1]>power*A[k][0])throw Error([C,k,t]);checked++;
 }
}
console.log(A.slice(1,10).map(x=>x.join('/')),checked);
```

## A certified enclosure for the limiting prefactor

Writing d_k=A_{k+1}−A_k, the difference recurrence averages prior d_j from floor(k/2) and ceil(k/2) up through k−1, then divides by k. In fact
```
0 ≤ d_k ≤ 6/[(k+2)(k+3)].
```
The base d_1=1/2 is equality. Using telescoping at the next step, the even-k bound follows from (k+4)(k+2) ≥ (k+3)(k+2). For odd k, the mean of the reciprocal start terms is 1/(k+3)+1/(k+5). Subtract 1/(k+2) and divide by k. The desired comparison reduces to 2(k+4)(k+2) ≤ (2k+3)(k+5), or k≥1. Summing the bound gives A_infinity−A_k ≤ 6/(k+2).

The following directed integer arithmetic encloses the limiting prefactor between **2.57313999719 and 2.57319999601**. This is the tail prefactor, not the leading mean coefficient.

```js
const N=100000,B=10n**24n,L=[0n,B],U=[0n,B],pl=[0n,0n,B],pu=[0n,0n,B];
for(let k=2;k<=N;k++){
 const m=k>>1,d=BigInt(2*k-2),v=k%2?1n:3n;
 const lo=v*L[m]+4n*(pl[k]-pl[m+1]),hi=v*U[m]+4n*(pu[k]-pu[m+1]);
 L[k]=lo/d;U[k]=(hi+d-1n)/d;pl[k+1]=pl[k]+L[k];pu[k+1]=pu[k]+U[k];
}
const den=BigInt(N+2);
const low=L[N],high=U[N]+(6n*B+den-1n)/den;
console.log(String(low),String(high));
```
