# The Fermat near-square probe periods are exact, not just sufficient

In the [sharp near-square exclusion](https://github.com/eliottcassidy2000/math/commit/cda2229508eb2b284f35b3cd81bba7fbe9afef4b), an odd prime p probes whether
```
(a_n+1+C_n k)²−F_n
```
is a square modulo p (zero allowed), where a_n=2^(2^(n−1)), F_n=a_n²+1 and C_n=2^(2n+3). The archived replay gives sufficient periods. **They are the exact least eventual periods** of the complete slot masks. If ord_p(2)=2^v d with d odd, that period is
```
L_p=lcm(ord_p(2)/gcd(ord_p(2),2), ord_d(2)),
```
with ord_1(2)=1. The finite-bank conjunction over all slot residues has exact period the lcm of its individual periods, even if slots are restricted to k≡1 mod 8. In particular 240 for the base bank, and 20,160 for the inherited and final banks, cannot be reduced as global time periods of those masks. This does not rule out a smaller representation of a finite interval, a different bank, or a new factor. The [Fermat–Pythagorean atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/2430e8d915adfb9c5af918bc0c322303adcd490c) cautions that data available for composite F_n are not primality tests; this is a probe-reconstruction statement.

## Recover a normalized conic from just its mask

Over F_p for p≥5, put H=(a+1)/C and D=(a²+1)/C², and assume D≠0. Translate to t=k+H. The mask records exactly those t with t²−D square or zero. Let χ be the quadratic character with χ(0)=0. Counting solutions to (t−y)(t+y)=D gives p−1 points, so Σ_t χ(t²−D)=−1. It follows that the mask size is (p+χ(D))/2. In particular it is nonempty and proper, and determines χ(D).

In the original slot labels the mask is invariant under reflection about −H. This center is unique: two distinct centers would generate a nonidentity translation, which acts transitively on F_p and would make the mask full or empty. Recover H from that center. Finally its centered sum of t² modulo p is
```
sum_{t in mask} t² = ((1+2χ(D))/4) D   in F_p.
```
Indeed the mask indicator is (1+χ(t²−D)+1_{t²=D})/2. In the product t²(t²−D)^((p−1)/2), the only term with a positive exponent divisible by p−1 is t^(p−1), with coefficient −((p−1)/2)D; the sum of that power over F_p is −1. Thus the quadratic-character part sums to ((p−1)/2)D=−D/2, and the zero indicator contributes (1+χ(D))D. The constant-indicator term sums to zero. The coefficient is either 3/4 or −1/4, nonzero for p≥5. This recovers D. The excluded case D=0 is exactly the full mask and does not recover a center.

For a≠−1 and a nonzero, a second parameter pair (a',C') yields the same nondegenerate mask exactly when
```
(a',C')=(a,C)  or  (a^(-1), C/a).
```
Use equality of H and D/H². Cross multiplication of (a²+1)/(a+1)² yields 2(a'−a)(1−aa')=0, and equality of H fixes C'. If a=−1 then H=0 forces a'=−1 and D fixes C up to sign, agreeing with the same rule.

## Why the reciprocal ambiguity does not shorten a time period

At n≥v+1, a_n has odd order d, so cannot be −1 or satisfy a_n²=−1. Its least period is ord_d(2), by the exponent modulo d. C_n runs with least period ord_p(2)/gcd(ord_p(2),2). Suppose s is an eventual period of the Boolean masks. Set λ=C_(n+s)/C_n=2^(2s), independent of n. If λ≠1, the only way the mask can recur at every large n is the reciprocal identification, forcing a_n=1/λ at all those n. But a_(n+1)=a_n², so a constant nonzero tail must be 1, a contradiction to λ≠1. Therefore λ=1; the reciprocal identification can only coincide with the identity (it requires a_n=1), and a_(n+s)=a_n for all large n. Both individual periods divide s, as claimed. At p=3 the settled mask is constant and the formula is directly 1.

For a finite prime bank the accepted slot labels form a Cartesian product under CRT, with every local mask nonempty. Projecting this product recovers each local mask. The same argument works on k≡1 mod 8 because the odd primes are coprime to eight. Hence the lcm is necessary for the conjunction, not just for the comparison vector. At a fixed settled n, the exact density of accepted slots on the dyadic wheel k=4^j(1+8t), j,t≥0, is (1/6)∏_p (p+χ_p(F_n))/(2p) as a density among all positive slots: sum the disjoint 4^j strata and use CRT on each. This is a local modular survivor density; it does not count integer-square discriminants.

```js
const g=(a,b)=>b?g(b,a%b):a, l=(a,b)=>a/g(a,b)*b;
const pow=(a,n,p)=>{let r=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)r=r*a%p;return r;};
const ord=p=>{if(p===1)return 1;let r=2%p,n=1;while(r!==1){r=2*r%p;n++;}return n;};
function normal(p,a,C){const c=pow(C,p-2,p);return [(a+1)*c%p,(a*a+1)*c%p*c%p];}
function dots(p,n){
 const o=ord(p),a=pow(2,pow(2,n-1,o),p),C=pow(2,2*n+3,p);
 const [A,D]=normal(p,a,C),S=new Set();
 for(let x=0;x<p;x++)S.add(x*x%p);
 return Array.from({length:p},(_,k)=>+S.has((((k+A)*(k+A)%p-D)+p)%p)).join("");
}
function table(p){
 let o=ord(p),d=o,v=0;while(d%2===0){d/=2;v++;}
 const L=l(o/g(o,2),ord(d));
 return {p,o,d,v,L};
}
function compare(p){
 const sq=Array(p).fill(0),seen=new Map();
 for(let x=0;x<p;x++)sq[x*x%p]=1;
 for(let h=0;h<p;h++)for(let D=1;D<p;D++){
  const A=[];for(let k=0;k<p;k++)if(sq[((k+h)*(k+h)%p-D+p)%p])A.push(k);
  const sig=A.join(),U=A.map(k=>(k+h)%p),sum=U.reduce((s,k)=>(s+k*k)%p,0);
  const chi=sq[D]?1:-1;
  if(A.length!==(p+chi)/2||(4*sum-(1+2*chi)*D)%p!==0||seen.has(sig))throw Error([p,h,D]);
  seen.set(sig,[h,D]);
 }
}
function firstPeriod(p){
 const {L,v}=table(p), rows=Array.from({length:L},(_,i)=>dots(p,i+v+1));
 if(rows[0]!==dots(p,L+v+1))throw Error("not periodic");
 for(let j=1;j<=L;j++)if(L%j===0&&rows.every((x,i)=>x===rows[i%j]))return j;
}
const P=[3,5,7,11,13,17,31,41,61,151,241,331,1321,257,65537],A=[6700417,641,274177,19,631,73,37,109,181,433,3361,2521,5419,1009,1429],E=[29,43,71,97,113,127,193,211,281,337,421,449];
for(const p of [5,7,11,13,17,19,23,29,31,37,41,43,47,53,59])compare(p);
for(const p of [...P,...A,...E].filter(p=>p<=257))if(firstPeriod(p)!==table(p).L)throw Error(p);
const carriers=[P,[...P,...A],[...P,...A,...E]].map(B=>B.reduce((L,p)=>l(L,table(p).L),1));
if(JSON.stringify(carriers)!=="[240,20160,20160]")throw Error("carrier");
```

## Addendum: two masks identify the entire inherited index phase

The full-mask period is not automatically a count of distinct reports: a reciprocal collision could make two time residues share a report without shortening the period. For an exact test, put T=ord_p(2)/gcd(ord_p(2),2) and r=ord_d(2), with d>1. For settled indices n,n'≥2, write Δ=n'−n. A nontrivial collision requires the reciprocal branch. Its two conditions are
```
2^Δ ≡ −1 mod d,                 Δ ≡ −2^(n−2) mod T.
```
The first expresses a_(n')=a_n^(-1) (use inverses when Δ<0), and the second comes from C_(n')/C_n=a_n^(-1). The first is possible exactly when r is even and 2^(r/2)=−1 mod d, in which case Δ≡r/2 mod r. Thus the full condition is a two-congruence CRT test; a report has at most one other phase in its fiber. In particular if v≥2 and the required half-order r/2 is odd, there is no collision: the second condition requires Δ even. The trivial d=1 case is also injective, as a_n is constant and the mask recovers C_n.

The inherited bank has exactly **one** two-prime subset with lcm of periods 20,160: {274177,2521}. The period at 274177 is 64 from ord_p(2)=128 (d=1), and the period at 2521 is 1260 from ord_p(2)=1260, d=315. At 2521, any reciprocal Δ must be odd already modulo 3, whereas the C congruence requires an even Δ. Both masks are therefore individually injective on their time residues. Their two full reports jointly recover n mod 20,160. No single prime in the bank has that period. The supplemental primes do not create another such pair. This is phase decoding, not rejection coverage; the two-mask bank cannot replace the original exclusion certificate.

There is a separate scalar observation: repeatedly reading only the fixed slot k=1 at these same two primes already gives a two-bit time series of exact period 20,160. One such two-bit reading is not enough to decode the phase. The scalar claim and unique pair are checked below by finite comparison (after running the first replay definitions).
```js
function scalarPeriod(p,k){
 const {L,v,o}=table(p),sq=new Uint8Array(p);
 for(let x=0;x<p;x++)sq[x*x%p]=1;
 const bit=Array.from({length:L},(_,i)=>{
  const n=i+v+1, a=pow(2,pow(2,n-1,o),p), C=pow(2,2*n+3,p);
  const x=(a+1+C*k)%p;
  return sq[((x*x-a*a-1)%p+p)%p];
 });
 for(let s=1;s<=L;s++)if(L%s===0&&bit.every((x,i)=>x===bit[i%s]))return s;
}
const bank=[...P,...A,...E], good=[];
for(let i=0;i<bank.length;i++)for(let j=0;j<i;j++)
 if(l(table(bank[i]).L,table(bank[j]).L)===20160)good.push([bank[j],bank[i]]);
if(JSON.stringify(good)!=="[[274177,2521]]"||scalarPeriod(274177,1)!==64||
 scalarPeriod(2521,1)!==1260)throw Error("phase tag");
```
