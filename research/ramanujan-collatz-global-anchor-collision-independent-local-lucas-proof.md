# Global odd-anchor slope collision classification: independent small-prime and Lucas proof

**Theorem.** For a nonzero odd integer anchor a with 3-free part A>1, the distinct positive odd exponent slopes collide modulo multiplication by powers of 3 if and only if A=5 and {p,m}={25,27}. This is about the slope class of frozen derivative rows, not actual positive Collatz orbit meetings or global convergence.

This independently confirms Lagrange's contemporaneous complete Mordell-table computation, without reading a six-figure integral-point database. Ingredients: [our exact slope collision equation](https://github.com/eliottcassidy2000/math/blob/6a0cb07cbb875252c8fbe94201e404d123fa1007/research/ramanujan-collatz-frozen-anchor-pair-classification-and-no-triples.md), [the gap-122 Lebesgue–Nagell fence](https://github.com/eliottcassidy2000/math/blob/2891742dfed1ba447406a542a49cd5160feee341/research/ramanujan-collatz-anchor-nagell-uniform-gap-122.md), [Hadwiger's per-anchor cutoff](https://github.com/eliottcassidy2000/each-problem/commit/09d9a1f0a853debd53a50e0f08170821a90d9d4b), Lagrange's uniform Laurent argument, and the primary Lucas primitive divisor theorem.

## 1. Uniform finite gap bound, checked from the source

Use d=m-p, t=3^k-A^d>0, t|d, g=d/t odd; p=g A^d,m=g3^k; k odd, gcd(k,d)=1, t=2 mod24,d=2 mod4. Aside from the known pair, t>=122 by the cited Lebesgue–Nagell table.

Let Lambda=k log3-d log A. It is nonzero since A is coprime to3, and 0<Lambda<=d/A^d. Laurent's [Corollary 2, Table 1, m=10](https://www.impan.pl/shop/en/publication/transaction/download/product/82485#page=4) gives log|Lambda| >= -25.2*log3*log A* max(10,log b'+0.38)^2, with degree D=1, legitimate heights log3,log A, and b'=d/log3+k/log A<2d. Both bases exceed e, are real positive and multiplicatively independent. The upper bound for Lambda then requires
    d-log(d)/log5 <= 25.2*log3*max(10,log(2d)+0.38)^2.
At d=2774 the left side exceeds 2769 and the right side is less than 2769 (it is 2768.503...). Thereafter the left derivative is >0.99 while the right derivative is <0.2 (zero up to the max transition; on the increasing branch log(2d)+0.38 divided by d decreases). Hence d<2774, and since d=2 mod4 we have d<=2770. This is a modest sharpening of 2800, not a new logarithmic-form theorem.

## 2. Complete small-prime exclusion: 201 -> 46 -> 18 -> 6

Enumerate all 201 pairs (t,d): 122<=t<=2770, t=2 mod24, d an odd multiple of t, d<=2770. For prime q>=5 let o=ord_q(3). If k has residue i modulo o, then gcd(i,gcd(2d,o))=1 is necessary. The remaining condition is that 3^i-t is a d-th power mod q, including zero. The latter is exactly x=0 or x^((q-1)/gcd(d,q-1))=1 in F_q.

- Require a legal exponent class independently at every prime q<=5000: 46 pairs remain.
- Put M=665280. Intersect all legal exponent classes on one common residue k modulo M, for the primes q<=10000 with o|M. All 18 survivors have exactly one residue modulo M.
- For 12 of these pairs, a further one or two primes suffice, taking the exact common CRT lift each time rather than resetting k independently.

The remaining six pairs are (242,242), (242,726), (242,1694), (242,2178), (242,2662), (2186,2186). All six are excluded in the next section, using only two tiny Lucas sequences.

Exact replay (all multiplications and residues are within safe JS integer range; the final CRT products stay below M times the corresponding d factors):
```js
function sieve(){
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const mp=(a,e,p)=>{let r=1;for(;e;e=Math.floor(e/2),a=a*a%p)if(e%2)r=r*a%p;return r};
 function prime(p){if(p<2)return false;for(let i=2;i*i<=p;i++)if(p%i===0)return false;return true}
 function row(p){if(!prime(p))throw Error("prime");let V=[1],r=3%p;while(r!==1){V.push(r);r=r*3%p}return {p,V,o:V.length}}
 const Q=Array.from({length:4998},(_,i)=>5+2*i).filter(p=>p<=10000&&prime(p)).map(row);
 const pass=(t,d,q,k)=>{if(gcd(k,gcd(2*d,q.o))!==1)return false;let a=(q.V[k]-t%q.p+q.p)%q.p;return !a||mp(a,(q.p-1)/gcd(d,q.p-1),q.p)===1};
 let P=[];for(let t=122;t<=2770;t+=24)for(let d=t;d<=2770;d+=2*t)P.push([t,d]);
 let first=P.filter(([t,d])=>Q.filter(q=>q.p<=5000).every(q=>q.V.some((_,k)=>pass(t,d,q,k))));
 const M=665280;let second=[];
 for(let [t,d] of first){
  let C=Q.filter(q=>M%q.o===0).map(q=>({o:q.o,A:q.V.map((_,k)=>pass(t,d,q,k))})).sort((a,b)=>a.A.filter(Boolean).length/a.o-b.A.filter(Boolean).length/b.o);
  let K=[];for(let k=1;k<M;k+=2)if(gcd(k,gcd(d,M))===1&&C.every(q=>q.A[k%q.o]))K.push(k);
  if(K.length)second.push({t,d,K});
 }
 const extra={122:[367,733],194:[389,971],362:[1087],818:[1637,4091],914:[13711],1226:[6131],1346:[2693,24229],1658:[8291],1994:[3989,23929],2018:[30271],2066:[4133,6199],2138:[10691,12829]};
 let rem=[];
 for(let {t,d,K} of second){
  if(!extra[t]){rem.push([t,d]);continue}
  let mod=M;
  for(let p of extra[t]){
   let q=row(p),f=q.o/gcd(mod,q.o),next=[];
   for(let k of K)for(let j=0;j<f;j++){
    let x=k+j*mod;if(pass(t,d,q,x%q.o))next.push(x)
   }
   K=next;mod*=f;
  }
  if(K.length)throw Error("extra "+t);
 }
 return {total:P.length,first:first.length,second:second.length,rem};
}
const r=sieve();
if(r.total!==201||r.first!==46||r.second!==18||
 JSON.stringify(r.rem)!=="[[242,242],[242,726],[242,1694],[242,2178],[242,2662],[2186,2186]]")throw Error("certificate");
```

## 3. Exact residual closure by primitive divisors

Use the [Bilu–Hanrot–Voutier theorem, J. reine angew. Math. 539 (2001), DOI 10.1515/crll.2001.080](https://doi.org/10.1515/crll.2001.080): every Lucas number of index >30 has a primitive prime divisor. The theorem applies to conjugate algebraic-integer pairs whose trace and norm are coprime nonzero rational integers and whose quotient is not a root of unity.

**t=242=2*11².** Put X=A^(d/2), so X²+2*11²=3^k and X is prime to 3. In Z[sqrt(-2)] both prime ideal factors over3 are principal (norm3 generator alpha=1+sqrt(-2)). The ideals of X+11sqrt(-2) and its conjugate are coprime, since any common prime must lie above3 and would divide 2X. Thus X+11sqrt(-2)=±alpha^k or its conjugate (units ±1). The imaginary coefficient is the Lucas number
    U_k=(alpha^k-conj(alpha)^k)/(alpha-conj(alpha))=±11.
Trace2 and norm3 are coprime; the quotient has opposite prime-ideal valuations and is not a root of unity. But U_5=-11; 11 cannot be a primitive divisor at k>30. Therefore k<=30. Exact recurrence U_(n+2)=2U_(n+1)-3U_n, U_0=0,U_1=1, has |U_n|=11 through30 only at n=5. This gives X²=3^5-242=1, impossible for A>=5 and d>=242.

**t=2186=2*1093.** This is squarefree (1093 is prime, trial division through33). The ring of integers of Q(sqrt(-2186)) is Z[sqrt(-2186)], with units ±1. The prime3 splits since -2186=1 mod3. Put beta=1+sqrt(-2186); its norm 2187=3^7 and its ideals above3 are coprime to its conjugate. Hence (beta)=P^7 for one prime ideal above3. P is not principal: an element of norm3 would have a²+2186b²=3, impossible. Thus its class has exactly order7. For any X²+2186=3^k the ideals of X±sqrt(-2186) are again coprime, so k=7n and X+sqrt(-2186)=±beta^n or its conjugate. This time the Lucas coefficient is ±1. Trace2,norm2187 are coprime and the quotient has distinct prime valuations. The same theorem implies n<=30, and the recurrence with trace2,norm2187 has |U_n|=1 only at n=1 through30. Then X²=2187-2186=1, impossible.

The recurrences can be checked using just:
```js
for(const [c,B,target,answer] of [[2n,3n,11n,5],[2186n,2187n,1n,1]]){
 let a=0n,b=1n,h=[];
 for(let n=1;n<=30;n++){if(b===target||b===-target)h.push(n);[a,b]=[b,2n*b-B*a]}
 if(h.join()!=String(answer))throw Error("Lucas");
}
```

This exhausts the entire reduced collision bank. The actual pair 25,27 at A=5 satisfies the equation with d=t=2,k=3. Multiplication of the anchor by a power of3 leaves this classification unchanged. In particular no undiscovered slope collision at any odd anchor A>1 can be hidden beyond the former million-exponent or gap-122 fences.

## Scope and historical connections
A=1 retains the ordinary 3-free class rule (not included in the theorem). The proof uses Laurent and BHV exactly where an effective arithmetic source condition is needed, and the bounded D table only for the five small t. The independent modular sieve does not rely on the much larger [Bennett–Ghadermarzi complete Mordell table](https://doi.org/10.1112/S1461157015000182) used in Lagrange's simultaneous closure. It supplies a substantially smaller cross-check, not a claim to precedence. Prior [Lucas/Mersenne returns](https://github.com/eliottcassidy2000/math/commit/3e81b8657650234674de4893aa3acfe6108a29ac), [ramified Farey charts](https://github.com/eliottcassidy2000/math/commit/0bb64ab884a40dc672b8cd0874f7d5b81fe228b6) and [prime-exponent registers](https://github.com/eliottcassidy2000/math/commit/cd2be2de34ac23d8435848b09ad6ff0871e46eb0) become literal proof tools here. No claim about real positive Collatz convergence, physical-site meeting, or an unrelated open problem.
