# Two multiples suffice for the shifted Gilbreath packet

**Proved (local admissibility, not prime realization).** Extend the six named head offsets by a constant arithmetic tail:
```
E_j(a) = (0,0,4,18,34,34,70,70,...)[j] + 2ja,   0 <= j < t+6.
```
Let P(t) be the product of the odd primes at most t. For every t >= 5, the least locally admissible positive shift is **P(t) or 2P(t)**. The factor 2 is genuinely necessary, even for 16,572 endpoints (t=16,566).

This sharpens the [primorial spine and six-position fringe test](https://github.com/eliottcassidy2000/math/blob/bc09b2df3218518a8d42b32067f974b3448d49ef/research/gilbreath-shift-packet-exact-primorial-tail-window.md), which gives 13 multiples. It uses the [bounded integer-lift atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bounded-integer-lift-of-residue-paths.md) in the reverse direction: retain the six marked head addresses after the tail becomes a single modular orbit. Motivation: the [three certified ten-prime packets](https://github.com/eliottcassidy2000/math/blob/6cbe1a8f3e3bbda63a0f49b59f20d01f6c7d86ce/research/gilbreath-shift-fifteen-three-certified-ten-prime-packets.md) show the short pattern really occurs. This result does not certify new prime packets.

## Six missing phases reduce to two

The existing spine proof forces P(t) to divide a. Only an odd prime q=t+d with 1 <= d <= 6 can then obstruct. If a is zero modulo q, the five possible offset constants do not fill q. Otherwise normalize the residue by subtracting 70 and dividing by 2a. The t tail indices fill every phase except 6-d through 5, modulo q. A missing phase h can be supplied by the head index j precisely when
```
2a(h-j) = T_j - 70  (mod q),   T = (0,0,4,18,34,34).
```

For q>700, this is a rational intersection calculation. The case h=j cannot furnish the phase. For the other entries, the numerator is at most 70 in magnitude and the denominator at most 10. Equality mod q between two such fractions with h in {3,4,5} can only come from actual rational equality: both numerators are negative, and for h=5 all denominators are positive. For h=3,4 a negative denominator has magnitude at most 4, so a cross determinant involving h=5 is at most 980 by this crude argument. More directly, the h=5 denominators are at most 10 and the numerators in index order are -70,-70,-66,-52,-36. In checking h=4, the only negative denominator is -2 at j=5, so the determinant is at most 10*36+2*70=500. In checking h=3 against the surviving h=5 fraction -70/8, the negative denominator is at worst -4 with numerator -36, giving at most 8*36+4*70=568. Positive denominators put the two products on the same side of zero and the determinant is at most 700.

The phase-5 list is {-7,-35/4,-11,-13,-18}. Only -35/4 also fills phase 4, and it does not fill phase 3. Thus d>=3 cannot obstruct at q>700. At most one of t+1 and t+2 is prime above 700. If it is t+2 there is just one bad residue; both P and 2P cannot hit it. If it is t+1, no member of the phase-5 list is twice another, even mod q>700: use common denominator 4 and observe all doubled numerators and differences are smaller than 700 in absolute value. Thus P and 2P cannot both fail. For t<=700 the exact modular replay below includes even the small exceptional coincidences, with no rational shortcut.

At t=16,566, the prime q=16,567 sees P(t) as -13, which supplies missing phase 5 from j=3. Thus P fails. The tail-only lower bound cannot see this failure: it matters which head index fills the last gap. In the replay through t=25,000, there are 13 values of t at which doubling is needed.

## Exact replay (JavaScript)

```js
const T=[0,0,4,18,34,34], max=25000;
const prime=Array(max+7).fill(true); prime[0]=prime[1]=false;
for(let p=2;p*p<prime.length;p++) if(prime[p])
  for(let n=p*p;n<prime.length;n+=p) prime[n]=false;
const bad=(q,d,a)=>a!==0 && Array.from({length:d},(_,i)=>6-d+i)
 .every(h=>T.some((z,j)=>(z-70+2*a*(j-h))%q===0));
const failures=[];
let P=15n;
for(let t=5;t<=max;t++){
 if(t>5&&prime[t]) P*=BigInt(t);
 const data=[]; 
 for(let q=t+1;q<=t+6;q++) if(prime[q])data.push([q,q-t,Number(P%BigInt(q))]);
 if(data.some(([q,d,a])=>bad(q,d,a))){
   if(data.some(([q,d,a])=>bad(q,d,2*a%q))) throw Error("both fail at "+t);
   failures.push([t,data.filter(([q,d,a])=>bad(q,d,a))]);
 }
}
const hits=(h)=>T.map((z,j)=>[z-70,2*(h-j)]).filter(([n,d])=>d);
const meet=(A,B)=>A.filter(([n,d])=>B.some(([m,e])=>n*e===m*d));
const A=hits(5), B=meet(A,hits(4));
if(B.length!==1 || B[0][0]!==-70 || B[0][1]!==8
 || meet(B,hits(3)).length || meet(A,A.map(([n,d])=>[2*n,d])).length)
 throw Error("rational test");
if(failures.map(x=>x[0]).join()!==
 "5,6,10,15,16,36,52,82,136,315,316,348,16566")
 throw Error("shift exceptions");
```

For an actual consecutive-prime realization above t, this is a necessary scale cost, not a bound on the first starting prime or proof that such a start exists. The same test provides no control over other prime-gap shapes or the Gilbreath wall.
