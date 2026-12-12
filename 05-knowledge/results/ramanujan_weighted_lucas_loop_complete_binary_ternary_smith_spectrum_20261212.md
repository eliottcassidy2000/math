# The full binary and ternary Smith spectrum of a weighted Lucas loop

December 12, 2026. Keep the loop length fixed. In the [weighted closure model](https://github.com/eliottcassidy2000/math/commit/4cf0f984287f24d0398170a8ec0e8ec303bf6e99), the only nonunit Smith factors are U_m(a) and (1+4a)U_m(a), where U_0=0,U_1=1,U_(j+2)=U_(j+1)+aU_j. This note classifies **every** possible local pair at 2 and 3 as the positive integer weight a varies. In particular, the 24-site loop can make the ternary gap between the factors arbitrarily large **while keeping the smaller valuation exactly one**. This is complementary to [Hadamard's deep-return control](https://github.com/eliottcassidy2000/math/commit/844656f200b1cace04439153fe2d3805de92da09), where both factors grow and the gap is one.

## Binary classification

For even a or 3∤m, both valuations are zero. Otherwise put k=v₂(a+1) and j=v₂(1+3a). For odd m the pair is (k,k); for even m it is (h,h), where
```text
h = k+j+v₂(m)−1.
```
Exactly one of k,j is 1 and the other can be any integer ≥2. Consequently, for odd m divisible by 3 the positive diagonal pairs run from (1,1) upward. For even m divisible by 3 they run from (v₂(m)+2,v₂(m)+2) upward with no gaps. There is no binary skew between factors, since 1+4a is odd.

Indeed even a gives U_m≡1 mod 2 for m≥1. For odd a, in the unramified quadratic splitting ring the root ratio r has residue order 3, and r−1 is a unit. The 2-adic valuations of r³−1 and r³+1 are respectively k and j, since r³−1 is U₃ times a unit and r³+1 is the Lucas sum λ_+³+λ_-³=1+3a times a unit. Lifting the exponent m/3 adds exactly the even-m correction above. The two valuation rails follow by comparing a≡1 and a≡3 mod 4.

## Ternary classification

Write D=1+4a and n=v₃(m).

| Weight class | Return valuation h=v₃(U_m) | Smith pair |
|---|---|---|
| a≡0 mod 3 | 0 | (0,0) |
| a≡1 mod 3, 4∤m | 0 | (0,0) |
| a≡1 mod 3, 4∣m | n+v₃(1+2a) | (h,h) |
| a≡2 mod 3, 3∤m | 0 | (0,v₃(D)) |
| a≡2 mod 3, 3∣m | n−1+v₃(a+1) | (h,h+v₃(D)) |

In the a≡1 class the reduction of the Lucas root ratio has order 4: U₁,U₂,U₃ are units and U₄=1+2a vanishes modulo 3. The roots are distinct and units, so lifting after taking the fourth power yields the row. For a≡2 the root ratio reduces to 1. The geometric sum is a unit if m is prime to 3; otherwise cube once, using U₃=1+a, and lift thereafter. The first cube clears the strict lifting threshold even when v₃(D)=1 (before cubing the distance from 1 has valuation v₃(D)/2).

There is one compatibility rule in the last row. If s=v₃(a+1) and t=v₃(D), then s,t≥1 and **every pair with min(s,t)=1 occurs, and no others do**. This follows from D=4(a+1)−3. Each depth >1 can be prescribed by one of two distinct congruence roots modulo 9, leaving depth one at the other; the third nonzero rail realizes s=t=1. Thus at m divisible by 3 the return and skew cannot both be driven deeper than their base simultaneously on this class.

At m=24 the exact ternary pair set is
```text
(0,0);
(h,h) for h≥2;
(h,h+1) for h≥1;
(1,1+t) for t≥1.
```
For instance a=20 makes D=81, so the pair is (1,5) and both binary valuations are zero. The binary possible pairs at this length are (0,0) and (h,h) for h≥5. The **joint** spectrum is the Cartesian product of these two lists: every prescribed pair is specified by finite congruences at its own prime, so CRT realizes both simultaneously with a positive a.

## Odd discriminant primes ≥5

There is a separate clean skew-control regime at every prime p≥5. Whenever p∣D, the exact pair is
```text
(v_p(m), v_p(m)+v_p(D)).
```
Both roots are units at p. With r their ratio, v_p(r−1)=v_p(D)/2≥1/2>1/(p−1), so lifting the exponent is valid immediately and the denominator cancels the original valuation. This also explains the exceptional extra step needed at 3. For any finite list of odd primes ≥5, prescribe arbitrary positive gaps t by choosing D≡p^t modulo p^(t+1) at each. They combine by CRT with independent binary and ternary choices; this does not constrain primes outside the selected list.

## Replay

The Node.js test checks 18,432 weight/length cases by evaluating the Lucas recurrence over the integers, including discriminant primes in the indicated range. This is an exact closure-precision calculation, not a result for prime Gilbreath rows.
```js

const v=(x,p)=>{let e=0;p=BigInt(p);while(x%p===0n){x/=p;e++}return e;};
function U(m,n){let p=0n,q=1n;for(let j=0;j<m;j++){[p,q]=[q,q+n*p];}return p;}
let N=0;
for(let m=1;m<=72;m++)for(let a=1;a<=256;a++){
 const A=BigInt(a), D=1n+4n*A,V=U(m,A), n2=v(BigInt(m),2), n3=v(BigInt(m),3);
 let w2=0,w3=0;
 if(a%2&&m%3===0)w2=v(A+1n,2)+(m%2===0?v(1n+3n*A,2)+n2-1:0);
 if(a%3===1&&m%4===0)w3=v(1n+2n*A,3)+n3;
 if(a%3===2&&m%3===0)w3=v(A+1n,3)+n3-1;
 if(w2!==v(V,2)||w3!==v(V,3))throw Error([m,a,w2,w3]);
 for(let p of [5,7,11,13,17,19,23,31])if(D%BigInt(p)===0n&&v(V,p)!==v(BigInt(m),p))throw Error('odd ramification');
 N++;
}
const a= (81n-1n)/4n,u=U(24,a);
if([v(u,2),v(u,3),v(u*(1n+4n*a),3)].join()!=="0,1,5")throw Error("example");
console.log(N);
```
