# Exact universal horizon for a marked drifting simple Cartier pole

**Proved.** The [stored-pole chain](https://app.slack.com/archives/C0CR5PHT4LR/p1797064659285479) gives the *latest possible* first failure, even against arbitrary fixed denominators and not just products of stored orbit poles. The exact test is an integral Newton interpolation along the p-power orbit. A marked simple pole needs only O(sqrt(e/K)) strides to certify an exponent K at precision p^e; the degree can shorten that horizon further.

## Setup and exact statement

Take a∈1+p Z_p for odd p, or a∈1+4 Z_2 at p=2. Assume a≠1 and let w=v_p(a−1). The marked observable is 1/(1−aX), and the fixed degree-d denominator B∈Z_p[X] has B(0)=1 and B(a^(−1))=0. We ask whether every section at stride p^l, l≥1, can be represented with denominator B^K modulo p^e. Its residue-r section is exactly a^r/(1−a^(p^l)X), so the residue index does not change the answer. Write E=ceil(e/K) and

    z_l = a^(−p^l),     W_j = j w + j(j−1)/2.

The exact universal horizon is

    H = max({0} ∪ { j: 1≤j≤d and W_j<E }).

Checking strides 1,...,H suffices for every such B. If H>0 there is a fixed denominator of degree at most d whose first failure is at precisely stride H. If an exact degree d is wanted, multiply the witness by (1+pX)^(d−H), a unit at all orbit nodes. When H=0 the requested precision passes automatically.

## The Newton coordinates give the actual failure index

Expand B in the monic Newton basis at z_0,z_1,...:

    B(X) = sum_(j=0)^d c_j D_j(X),    D_j(X)=product_(0≤i<j)(X−z_i).

The c_j are integral because each change from a monic polynomial of degree j uses no division, and c_0=B(z_0)=0. The orbit satisfies for k≠i

    v_p(z_k−z_i)=w+min(i,k).

For example if k>i this is v_p(a^(p^i(p^(k−i)−1))−1), since all inverse factors are units. A p-power increases the valuation of the difference from 1 by one on the indicated principal-unit group, while a power prime to p preserves it (both by binomial expansion). Thus D_j(z_l)=0 for j>l and v_p(D_j(z_l))=W_j for every l≥j. The conventional [p-ordering interpolation](https://collaborate.princeton.edu/en/publications/p-orderings-and-polynomial-functions-on-arbitrary-subsets-of-dede/) is particularly simple here: the Newton denominators have exactly the same valuation at every future orbit node.

The B^K representation at stride l exists if and only if B(z_l)^K vanishes modulo p^e: divide the cleared numerator by the unit-leading-coefficient linear polynomial 1−a^(p^l)X, and read its constant remainder at z_l. Hence stride l passes exactly if v_p(B(z_l))≥E.

Induct over l. Once all previous strides have passed, all prior coefficients satisfy v_p(c_j)+W_j≥E, so their terms cannot cancel a failure of c_l D_l(z_l). This proves, for each L≤d,

    first L strides pass  iff  v_p(c_j)+W_j≥E for all 1≤j≤L.

All j with W_j≥E pass automatically, proving the horizon even when B has roots nowhere else on the orbit. In contrast the witness B(X)=product_(0≤i<H)(1−a^(p^i)X) passes the first H−1 by exact vanishing, then has valuation W_H<E. It reaches the universal limit.

The same argument at the minimum threshold gives the exact common budget for a specified B: the least value of v_p(B(z_l)) over positive strides is V=min_(1≤j≤d)(v_p(c_j)+W_j). Attainment occurs at the first index realizing this minimum (all earlier contributions have strictly higher valuation there). Thus the least positive denominator exponent for *all* strides is max(1,ceil(e/V)). This also explains why a simple marked pole can save layers that an unmarked companion block cannot.

## Exact finite replay

This checks the Newton score criterion on five precision thresholds, 30 deterministic choices of integral coordinates, and p=2,3,5, using only modular orbit nodes. It also verifies the sharp delayed-failure denominator at each degree through seven.

```js
function pow(a,n,m){let r=1n;for(;n;n>>=1n,a=a*a%m)if(n&1n)r=r*a%m;return r;}
function val(x,p){if(!x)return Infinity;let v=0;while(x%p===0n){x/=p;v++;}return v;}
for(const pp of [2,3,5]){
 const p=BigInt(pp),w=pp===2?2:1,a=1n+p**BigInt(w),d=7;
 const W=j=>j*w+j*(j-1)/2;
 const Emax=W(d)+2,M=p**BigInt(Emax),phi=M-M/p;
 let z=[pow(a,phi-1n,M)];for(let j=1;j<=d+3;j++)z.push(pow(z.at(-1),p,M));
 for(const E of [1,w+1,W(3)+1,W(5)+1,Emax])for(let k=0;k<30;k++){
  const c=Array.from({length:d+1},(_,j)=>j?
    (BigInt((7*k+13*j)%19)-9n)*p**BigInt((j+3*k)%9):0n);
  if(k<d){c.fill(0n);c[k+1]=1n;}
  const first=c.findIndex((b,j)=>j&&val(b,p)+W(j)<E);
  const values=z.slice(1).map(x=>{
    let prod=1n,v=0n;for(let j=0;j<=d;j++){v=(v+c[j]*prod)%M;prod=prod*(x-z[j])%M;}return v;
  });
  const found=values.findIndex(v=>val(v,p)<E);
  if(found!==(first<0?-1:first-1))throw Error([pp,E,k,first,found]);
 }
}
```

This is for one marked simple pole with a fixed denominator containing it. A bank with repeated poles or several distinct principal-unit trajectories can require a different interpolation order or the full original-order test; it is not an integer prime-gap statement.
