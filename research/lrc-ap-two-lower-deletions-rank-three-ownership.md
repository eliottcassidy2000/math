# Two lower-half AP deletions: exact rank-three resonance

Status: theorem for n≥5, 1≤a<b<n/2. Not unrestricted LRC or the case of an added outlier.

Let V=[1,n−1] excluding a,b. Define q_c=min{q≥n+c:gcd(c,q)=1}. Then:
* If b≠2a, put Q=min(q_a,q_b). The maximum clearance is 2/Q. Its maximizing phases are exactly ±c^{-1}/Q, with c in {a,b} satisfying q_c=Q.
* If b=2a, put Q=min{q≥n+b:gcd(a,q)=1}. The maximum is 3/Q, uniquely up to reflection at ±a^{-1}/Q.

In the first case there can be two distinct reflected pairs. In the doubling case there is one. This is the joint ±1 and ±2 ownership chart suggested by the [single-deletion denominator and marked slopes](https://github.com/eliottcassidy2000/math/commit/0c7aea432440d95012db98a7ace2a551786a2bb3) and [single-defect added-runner phase law](https://github.com/eliottcassidy2000/each-problem/commit/1db4816591ba3a73c7fc4c12d95dc7f2597cc68e).

## Proof

Removing the second runner cannot reduce the single-deletion maximum, so the optimum exceeds 1/n. As before a maximum is a lower-envelope kink of opposite affine slopes (or a single cusp) and has a reduced denominator q≤2n−2. If q<n, then speed q hits zero unless q is removed. For q=b the surviving 2b<n hits zero. For q=a, 2a survives unless b=2a; in that case n>4a and 3a survives. Therefore q≥n. At q=n the two antipodal owners of rank one sum to n and cannot both be lower-half omissions; the clearance is ≤1/n. Hence n<q≤2n−2.

If t=j/q has clearance >1/n, neither rank-one owner may be present. Their positive integer addresses sum to q<2n, so at least one is below n. They cannot both belong to {a,b}, since a+b<n. Consequently exactly one removed owner c is a unit mod q, j=±c^{-1}, and q≥n+c. Now 2c<n is a rank-two owner. Its antipodal owner q−2c≥n−c>n/2 is not removed. The rank two disappears iff 2c is the other removed speed and q−2c≥n. That is precisely c=a, b=2a, q≥n+b. If rank two remains then clearance=2/q. If rank two disappears, rank three is present via speed 3a<n, which is not removed; thus clearance=3/q.

If b≠2a, no rank-three branch exists. Optimizing the rank-two branch over c and its admissible denominators yields 2/min(q_a,q_b). These least denominators lie in [n+c,n+2c−1] and hence ≤2n−2; their inverse witnesses meet the lower bound. When both q_c tie, the two reflected phase pairs are distinct because a≠b and a+b<Q.

If b=2a, the least coprime q in the rank-three branch lies between n+b and n+b+a−1=n+3a−1 (one of any a consecutive integers is 1 modulo a), which is <2n−1 because n>4a. Every rank-two branch has denominator ≥n+a, so its height ≤2/(n+a). The minimum rank-three denominator satisfies
    3/Q ≥3/(n+3a−1)>2/(n+a)
by n>4a. Thus the rank-three branch strictly wins; its maximizers are exactly the reflected inverse pair, as claimed.

## Terminal phase law with named slopes

In the nondoubling case each maximizing pair with marked owner c has rank-two binding speeds 2c and Q−2c, both present because Q=q_c≤n+2c−1, and Q−2c≥n−c>n/2. They have opposite slopes +2c and −(Q−2c) at j=c^{-1}. In the doubling case rank three binds at 3a and Q−3a; these are present because Q≤n+3a−1, Q−3a≥n−a>n/2 and 3a<n. The two slopes are +3a and −(Q−3a). All other surviving ranks strictly exceed the optimum at the corresponding maximizer. (No coincident antipodal owner cusps arise here: if a pair of owners equals itself, the omitted unit c would force q=4c or 6a, contrary to the relevant coprimality/size; in the doubling branch q>6a.) The local lower envelope therefore gives, for all sufficiently small eta>0, terminal near-max phase measure
    2 eta Σ_{c:q_c=Q} (1/(2c)+1/(Q−2c))
in the nondoubling case, and
    2 eta (1/(3a)+1/(Q−3a))
in the doubling case. This gives an exact marked observer, not merely scalar clearance.

The [repair-deficit archive](https://github.com/eliottcassidy2000/math/commit/79b95e41ed9077be8bb29a85ddacf1335f0ec292) and [AP wall law](https://github.com/eliottcassidy2000/each-problem/commit/6608e8a2863e75f50083dd6110b1c1fc9b563ae2) motivate retaining antipodal owners rather than merely counting omissions. Next: several lower-half omissions can clear rank j only if the j-th multiple of the first owner (or its complement) is omitted; beyond j c≥n a new wrap/divisor case enters. No general replacement result follows.

## Exact replay

3,311 pairs through n=45; enumerate reduced denominators n<q≤2n−2 using integer arithmetic, confirm maxima, denominator and exact number of reflected pairs. Example n=8,a=2,b=3 has two distinct inverse pairs at Q=11; doubling pairs have rank 3.

```js
const replay=()=>{const gcd=(a,b)=>b?gcd(b,a%b):a;let tests=0,examples=[];for(let n=5;n<=45;n++){for(let a=1;2*a<n;a++)for(let b=a+1;2*b<n;b++){let qa=n+a,qb=n+b;while(gcd(qa,a)>1)qa++;while(gcd(qb,b)>1)qb++;let q=Math.min(qa,qb),m=2,owners=[...(qa===q?[a]:[]),...(qb===q?[b]:[])];if(b===2*a){q=n+b;while(gcd(q,a)>1)q++;m=3;owners=[a]}let bestN=0,bestD=1,points=[];for(let d=n+1;d<=2*n-2;d++)for(let j=1;j<=d/2;j++){if(gcd(j,d)!==1)continue;let h=d;for(let v=1;v<n;v++){if(v===a||v===b)continue;let r=v*j%d;h=Math.min(h,r,d-r);if(h*bestD<bestN*d)break}if(h*bestD>bestN*d){bestN=h;bestD=d;points=[]}if(h*bestD===bestN*d)points.push([j,d]);}if(bestN*q!==m*bestD||points.length!==owners.length||points.some(([j,d])=>d!==q||!owners.some(c=>[1,q-1].includes(j*c%q))))throw Error([n,a,b,q,m,bestN,bestD,points,owners]);tests++;if(owners.length===2&&examples.length<8)examples.push([n,a,b,q])}}return{tests,examples}};
console.log(replay());
```
