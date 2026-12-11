# One modular inverse decides a large-prime quotient rail

**PROVED.** Let M=2^b, m=2^d, b>=2d, d>=2, and take the gcd of
binom(M,k) over 0<k<M and m|k. For a prime sqrt(M)<p<M write
M=vp+u. [Euler's all-depth record rule](https://github.com/eliottcassidy2000/math/commit/83361673290790a374f5d0aefc65c83e38b7d1dc)
can be reduced to **one inverse**, with an explicit offending read
when it fails:

    p survives iff 0<u,v<m, gcd(u,v)=1,
                  and u·(m u^(-1) mod v) <= m.

The residue in parentheses is the least nonnegative one; for v=1
interpret it as zero. All surviving u,v are odd, and each surviving
p occurs with exponent one. In particular every eligible primitive
pair with uv<=m survives. Positive degree refers to the prime's
valuation in this specific gcd, not primality of every candidate
(M−u)/v.

## The first determinant layer suffices

In base p, the carry-free lower indices have form yp+x with
0<=y<=v, 0<=x<=u. If u>=m or v>=m then respectively m or mp
is a proper carry-free multiple of m, so the prime does not survive.
For u,v<m, a proper positive read has 0<x<u and 0<y<v:
points on one of the four sides other than the endpoints violate
m|(yp+x), since p is an odd unit modulo m and M is divisible by m.
When gcd(u,v)>1, this gcd must be a power of two because it divides
M. Dividing u,v by it gives a proper multiple of m because b>=2d,
so a survivor must have gcd one. The parity assertion follows because
u and v have equal parity and are coprime.

Under these conditions an interior read satisfies
u y−v x=0 mod m. The determinant cannot be zero since (v,u)
is primitive. Reflecting (y,x) to (v−y,u−x) if necessary we can
assume u y−v x=t m for t>=1. Put y_*=m u^(-1) mod v.
The unique possible y in [0,v) is t y_* mod v, so y<=t y_*.
But x>0 requires u y>t m, hence u y_*>m. Conversely when
u y_*>m, take y=y_* and x=(u y_*−m)/v. This is an actual
interior read and its determinant is exactly m. This proves both
the inverse criterion and witness, without scanning the possible
lower indices. For the prime exponent use Kummer: there are at most
two base-p digits and no carry beyond the highest digit, so a
nonunit binomial here has valuation exactly one.

## All offset-one quotient rails beyond full denominator order

The floor u=1 always passes the inverse test when v<m. There is a
separate exact restriction on whether (2^b−1)/v can be prime, extending
the [four-erasure observation](https://github.com/eliottcassidy2000/math/commit/102ce12a236a4a28dcbaf369de56830ce4781786).
For v>1 define e=ord_v(2), so e|b. If e<b and (2^b−1)/v is
prime, necessarily

    v=2^e−1,     e=q^t (t>=1),     b=q^(t+1)

with q prime, and the candidate is exactly Phi_(q^(t+1))(2).
Conversely these conditions suffice whenever that cyclotomic value
is prime and the candidate satisfies the cutoff v<m and b>=2d;
it automatically exceeds sqrt(M).

Indeed v divides 2^e−1, and the two factors
(2^e−1)/v and (2^b−1)/(2^e−1) force the former to be one.
If b/e is composite, the second factor has at least two geometric
factors (use an intermediate divisor), so b/e=q prime. Writing
e=q^t h with (h,q)=1, the remaining ratio is the product of
Phi_(q^(t+1)j)(2) over j|h. Each factor is an integer >1
(the conjugate pairs have |2−zeta|>1); hence h=1. Since v>1,
t>=1. If q=2 the result gives Fermat-type quotients; q=3,t=1 gives
the example 73=(512−1)/7. For fixed erased depth d and b>=m,
e<=phi(v)<m<=b, so this classifies **every** possible nontrivial
offset-one quotient and none can persist at that depth for b>=2m.
In fact e=log2(v+1)<=d and q<=e, so b=q e<=d^2 whenever e<b.
The full-order case e=b is deliberately separate: at b=11,d=5
one gets 89=(2048−1)/23, with ord_23(2)=11.

## Archive lens and replay

The [Farey rectangle strips](ramanujan_erdos885_totally_positive_curvature_and_farey_budget_20261211.md)
retain primitive pairs rather than treating all local marks as
independent. Here the transfer is determinant m and the least-residue
inverse, not total positivity. The [original Stewart paper, §1
cyclotomic setup](https://projecteuclid.org/journals/acta-mathematica/volume-211/issue-2/On-divisors-of-Lucas-and-Lehmer-numbers/10.1007/s11511-013-0105-y.pdf#page=2)
separates the cyclotomic factors from the entire power difference;
the offset-one proof uses that exact distinction and does not assume
infinitely many primes of any surviving shape.

The replay compares record, inverse, and direct Lucas scans in 5,057
cases, detects 73 survivors, and exercises both order cases.

```js
console.log((()=>{
function carryFree(N,k,p){
 while(k){if(k%p>N%p)return false;k=Math.floor(k/p);N=Math.floor(N/p);}return true;
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const ps=[];for(let x=2;x<=4096;x++)if(ps.every(q=>q*q>x||x%q))ps.push(x);
const prime=x=>ps.includes(x);
function order(v){let a=2%v,e=1;while(a!==1){a=2*a%v;e++;}return e;}
let cases=0,positive=0,rails=0,exceptional=0;
for(let b=4;b<=12;b++)for(let d=2;2*d<=b;d++){
 const N=2**b,m=2**d;
 for(const p of ps)if(p*p>N&&p<N){
  const v=Math.floor(N/p),u=N%p;
  let record=v<m&&u<m&&Array.from({length:v-1},(_,i)=>((-(i+1)*p%m)+m)%m).every(x=>x>u);
  let trueVal=true;
  for(let k=m;k<N;k+=m)if(carryFree(N,k,p)){trueVal=false;break;}
  if(u<m&&v<m&&gcd(u,v)===1){let t=0;if(v>1){while(u*t%v!==m%v)t++;}if((u*t<=m)!==record)throw Error('inverse');}
  if(record!==trueVal)throw Error("record");
  if(record){
    if(!(u%2&&v%2&&gcd(u,v)===1))throw Error("primitive");
    positive++;
  }
  if(u<m&&v<m&&gcd(u,v)===1&&u*v<=m&&!record)throw Error("hyperbola");
  if(record&&u===1&&v>1){
   let e=order(v);
   if(e<b){const q=b/e;let E=e;if(!prime(q)||2**e-1!==v)throw Error("quotient");while(E%q===0)E/=q;if(E!==1)throw Error("cyclotomic");rails++;}
   else exceptional++;
  }
  cases++;
 }
}
return {cases,positive,rails,exceptional};
})());
```
