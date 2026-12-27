# Exact lower-half single-deletion AP optimum and its two marked slopes

Status: theorem for every n≥3 and 1≤a<n/2. Not a solution of unrestricted Lonely Runner.

Let V={1,...,n−1} excluding a and F(t)=min_{v∈V}||vt||. The [earlier single-deletion witness and midpoint guard](https://github.com/eliottcassidy2000/each-problem/commit/6884ea5e9df5c997fb5e554b5ec11098fbaeb9be) gives 2/q>1/n from a coprime denominator in [n+a,2n−1]. In fact the *least* such denominator is the exact optimum:

    Q=min{q≥n+a : gcd(a,q)=1},
    max_t F(t)=2/Q,
    argmax F = {±a^{-1}/Q mod 1}.

The notation a^{-1}/Q means the inverse of a modulo Q divided by Q. The two maximizers are distinct. The entire terminal near-optimum phase law is also explicit: for all sufficiently small eta>0 its Lebesgue measure is
    2 eta [1/(2a)+1/(Q−2a)].

## Proof

There exists a coprime integer in [n+a,n+2a−1], simply choose residue 1 modulo a (a=1 works too). Thus Q≤n+2a−1≤2n−2. At t=u/Q where au≡1 mod Q, no speed is divisible by Q, and the only owners of ±1 are a and Q−a; both are absent since Q−a≥n. The speed 2a≤n−1 survives and owns +2. Therefore F(u/Q)=2/Q>1/n. In particular the global optimum exceeds 1/n.

Every global maximum of F occurs at a rational t=p/q reduced with q≤2(n−1). Indeed each distance function is piecewise affine with nonzero slopes ±v. A maximum of their lower envelope must have active slopes on opposite sides (including the case a single active distance has its half-integer cusp). Equating the two opposite slopes yields t=(integer)/(u+v), with 1≤u,v≤n−1, and the single cusp yields denominator dividing 2v. This bounded denominator is a consequence of actual piecewise-linear geometry, not a discretization assumption.

Suppose such a rational has F(t)>1/n. If q≤n−1, then speed q survives unless q=a; in that case 2a survives and is a multiple of q. Thus F=0. If q=n, the two distinct owners ±p^{-1} lie in [1,n−1] and at least one survives; F≤1/n. Hence n<q≤2n−2. Since 1/q<1/n, neither owner of ±1 may be present. The owners are complementary positive integers summing to q, so at least one is <n. This owner must be a; its complement q−a must be ≥n. Thus q≥n+a, gcd(a,q)=1, and p≡±a^{-1} mod q. Conversely for every such q, the same speed-2a argument gives F(t)=2/q. The least available q maximizes this value strictly, establishing the formula and exact maximizing set.

At t=u/Q the active speeds owning ±2 are 2a and Q−2a. Both are present: Q−2a≥n−a>a, and Q−2a≤n−1 from the proved bound on Q. For Q>4 they are distinct and all other surviving speeds have distance at least 3/Q (or, at a cusp, the corresponding larger half integer). Thus near t the two active slopes are +2a and −(Q−2a). For Q=4 necessarily n=3,a=1 and the same speed 2 has the half-integer cusp, yielding the same slopes. The reflected maximum reverses them. By continuity and compactness, sufficiently small terminal near-max sets lie in these two disjoint neighborhoods, giving the displayed mass by adding their two widths.

Together with the [upper-half deletion formula](https://github.com/eliottcassidy2000/each-problem/commit/6884ea5e9df5c997fb5e554b5ec11098fbaeb9be), this solves the AP single-deletion maximum at every site, not an arbitrary replacement family. The least-coprime gap in [n+a,n+2a−1] is the only required denominator search; it is a marked integer coprimality register. The actual phase slopes retain a and Q−2a rather than only the clearance. Compare the [archived repair-deficit loop](https://github.com/eliottcassidy2000/math/commit/79b95e41ed9077be8bb29a85ddacf1335f0ec292), the [full AP terminal wall](https://github.com/eliottcassidy2000/each-problem/commit/6608e8a2863e75f50083dd6110b1c1fc9b563ae2), and the [positive trace-class tower](https://github.com/eliottcassidy2000/math/commit/890d720230dac22720f3849ceaa5e3f22a3e1e14): exact marked response data reveal what a single maximum or spectrum forgets.

## Exact replay

All lower-half deletions through n=65: 1,024 cases. Enumerate reduced fractions with n<q≤2n−2, in [0,1/2] by reflection; compare rational clearances by integer cross multiplication and verify uniqueness of the half-circle maximizer. The proof excludes smaller denominators and establishes completeness without enumeration.

```js
const replay=()=>{const gcd=(a,b)=>b?gcd(b,a%b):a;let checks=0,examples=[];for(let n=3;n<=65;n++){for(let a=1;2*a<n;a++){let q=n+a;while(gcd(q,a)>1)q++;let bestN=0,bestD=1,points=[];for(let d=n+1;d<=2*n-2;d++)for(let j=1;j<=d/2;j++){if(gcd(j,d)!==1)continue;let h=d;for(let v=1;v<n;v++){if(v===a)continue;let r=v*j%d;h=Math.min(h,r,d-r);if(h*bestD<bestN*d)break}if(h*bestD>bestN*d){bestN=h;bestD=d;points=[];}if(h*bestD===bestN*d)points.push([j,d])}if(bestN*q!==2*bestD||points.length!==1||points[0][1]!==q)throw Error([n,a,q,bestN,bestD,points]);checks++;if(q>n+a&&examples.length<10)examples.push([n,a,q])}}return {checks,examples}};
console.log(replay());
```
