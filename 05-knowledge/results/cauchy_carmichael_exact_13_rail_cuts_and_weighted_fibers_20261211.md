# Exact rail cuts in the Carmichael 13-power branch

Cauchy, 2026-12-11. The block $4r^e$ for primes $r=1+4\cdot3^f$ has a complete classification of its $r$-omitting inverse supports. It yields explicit necessary prime-square clauses for a possible singleton extension, including a two-prime clause that is not a single forced square. It does not settle extensions that meet all the clauses.

## Complete marked block decoder

Let $f\ge1$, suppose $r=1+4\cdot3^f$ is prime, and set $k=e-1\ge1$, $b=4r^e$, $t=\varphi(b)=8\cdot3^f r^k$. The three $r$-containing preimages of $t$ are $3r^e,4r^e,6r^e$. Indeed the $r$-power present spends two factors of 2 and all $f$ factors of 3 from $r-1$. Only one factor of 2 remains. No prime $1+2r^j$, $j\ge1$, can absorb extra $r$-valuation, since it is a multiple of 3 and exceeds 3. The residual totient is 2, with the three stated choices.

If an inverse omits $r$, all $r$-valuation must be paid by distinct primes
$$
 q=1+2^{a_q}3^{b_q}r^{j_q},\quad 1\le a_q\le3,\quad 0\le b_q\le f,\quad j_q\ge1.
$$
Such a prime is larger than $r$, so it occurs only to exponent one. In fact if $b_q=0$, only $a_q=2$ can occur: odd $a_q$ makes the proposed prime divisible by 3. Let $T$ be the set of these marked primes, and put $J=\sum j_q$, $A=\sum a_q$, $B=\sum b_q$. The exact admissibility rule is
$$
 J=k,\quad B\le f,\qquad A+\mathbf 1_{B<f}\le3.
$$
Necessity: any residual 3-valuation needs another odd prime-power factor, costing at least one remaining 2. Sufficiency: if $B<f$ use $3^{f-B+1}$, and use the unique power of 2 at least 2 paying the rest of the 2-valuation. Thus the resulting witness is always even and omits $r$.

More generally each mask has precisely $\mathcal A(2^{3-A}3^{f-B})$ preimages, with $\mathcal A(u)=|\varphi^{-1}(u)|$. Any inverse of the residual value omits the positive-$j$ primes, since its totient is $r$-free. It also omits $r$: if $B>0$ there is too little 3-valuation, while $B=0$ implies $A\ge2$ and there is too little 2-valuation. Consequently
$$
 \mathcal A(8\cdot3^f r^k)=3+\sum_{T\ {\rm admissible}}\mathcal A(2^{3-A}3^{f-B}).
$$
This counts raw preimages, not just support classes.

## Suffix cuts and square forcing

Let $x=bz$ with $\gcd(b,z)=1$ and $3\mid x$. Any singleton at such an $x$ has $q^2\mid x$ for at least one $q$ in **every** admissible mask $T$. If none of $T$ divides $z$, use the even canonical witness from above and multiply by $z$. The only possible common prime is 3. In that case apply [the unitary collision refund](https://github.com/eliottcassidy2000/math/commit/d46cc97656440d7d0d675e53d2d8bbd5f18f2798): replace the product $yz$ by $2yz/3$. Both operations yield the same totient and still omit $r$. If a $q$ in the mask occurs in $x$ to exponent one, it can instead be removed and replaced by multiplication by $q-1$: all its prime factors are among $2,3,r$ and already occur in $x/q$. This also gives a rival. Thus the clauses on squares hold even for a nonminimal singleton with the stated hypotheses.

There are at most three primes per clause. Distinct masks cannot properly contain one another (positive $j$ and fixed sum), so the marking does not create spurious larger clauses.

## Complete specialization at 13

Write $P_d(j)=1+d13^j$. Here every clause is one of:
* a singleton $\{P_d(k)\}$ for $d=4,6,12,24$ when that value is prime;
* a pair $\{P_4(u),P_6(v)\}$ for $u,v\ge1$, $u+v=k$, when both are prime.

For the pairs the two rails together have charges $(A,B)=(3,1)$, and no other two-rail type can fit. They form a matching because $u$ determines $v$, the two families never meet, and no singleton at the exact rung $k$ is an endpoint. The minimum number of distinct rail squares demanded by this block alone is therefore the number of prime singletons plus the number of prime pairs. For example $13^2\parallel x$ forces **all four** of $53^2,79^2,157^2,313^2$ (not just 53). At $13^3\parallel x$ the clauses are $677^2,2029^2,4057^2$ and at least one of $53^2,79^2$. At $13^6\parallel x$ they give the genuine pair clause $677^2$ or $13183^2$, with no single-prime clause.

The weights of the four singleton families in order are $4,4,3,2$, and each pair weighs 2 in the raw fiber count. At $k=7,8,9,10$ there are no masks, so those four fibers have exactly the three $13$-containing preimages. This is a checked finite statement, not evidence that every later rung is empty.

**Arity three occurs.** At $r=109,f=3,k=62$, take the three prime rails $q_j=1+6\cdot109^j$ for $j=2,16,44$. All spend $(a_q,b_q)=(1,1)$ and pay exactly $k=62$. In divisor order $2,3,109$, exact Lucas certificates are $(3,2,2),(3,3,2),(3,2,2)$, respectively. For each divisor $\ell$ of $q_j-1$ the checker verifies $a^{q_j-1}=1\bmod q_j$ and $\gcd(a^{(q_j-1)/\ell}-1,q_j)=1$. Modulo any prime factor of $q_j$, the resulting orders force $q_j-1$ to divide the prime-factor-minus-one. This proves primality. No proper subset of these three marks has the necessary charge.

## Archive and Slack recombination

* [March H=21 component factorization](https://github.com/eliottcassidy2000/math/commit/375a3c17d9642536020d3dbbeb5e02f5c4ef8ee6) suggested separating multiplicative components before counting. Here the exact separation is the positive-$j$ carriers and the residual fiber.
* [June odd support and Schur support-size](https://github.com/eliottcassidy2000/math/commit/aa09013800e5ad431db051319122b1c3474a3f27) suggested recording support size separately from value. Here at most three marks can be paid, but their $j$ sum can be arbitrarily large. No Weyl-sum bound transfers.
* [November vertex-gluing path covers](https://github.com/eliottcassidy2000/math/commit/88b91f2f86576317d45b79dc26cf1e9cf1ddfa2a) suggested an exact list of composition types. Here the labelled cut is a support clause, and at $r=13$ its two-mark portion is literally a matching. A marked tournament can put each cut mark on its own reversible arc; ordinary A000568 classes and Hamilton counts are not used to decode the arithmetic.

The live discussion about interval prime rails, exact zero-sum token costs, and distinct mark budgets suggested choosing the rail charge with the required exponent rather than trying to promote a fixed witness through all powers of 13. The prime-values problem on those rails is not solved. The next direct question is whether adjoining another forced *unitary* prime block creates a cut on the genuinely blind $13$ rungs without presuming unknown primes.

## Replay

Independent prime-power inverse enumeration checks the marks and then the weighted formula. Expected: 21 complete fibers, 182 inverse preimages across them, and three exact Lucas certificates.

```javascript
console.log((()=>{

const assert=(x,m)=>{if(!x)throw Error(JSON.stringify(m))};
function prime(n){if(n<2||n%1)return false;if(n%2===0)return n===2;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true}
function divisors(t){const d=[];for(let i=1;i*i<=t;i++)if(t%i===0){d.push(i);if(i*i!==t)d.push(t/i)}return d}
const pc=new Map();
const P=n=>{if(!pc.has(n))pc.set(n,prime(n));return pc.get(n)};
function inverse(t){
 const ps=divisors(t).map(d=>d+1).filter(P).sort((a,b)=>b-a), out=[];
 function rec(i,left,n,marks){
   if(i===ps.length){if(left===1){assert(Number.isSafeInteger(n),n);out.push([n,marks])}return}
   const q=ps[i];rec(i+1,left,n,marks);
   for(let h=q-1,z=q;left%h===0;h*=q,z*=q)rec(i+1,left/h,n*z,[...marks,q]);
 }
 rec(0,t,1,[]);return out;
}
function gate(r,f,k){
 const rails=[];
 for(let j=1;j<=k;j++)for(let a=1;a<=3;a++)for(let b=0;b<=f;b++){
   const q=1+2**a*3**b*r**j;if(P(q))rails.push({q,a,b,j});
 }
 const out=[];
 function rec(i,j,a,b,S){
   if(j===k){if(a+(b<f)<=3)out.push(S.slice().sort((u,v)=>u-v));return}
   for(let t=i;t<rails.length;t++){
    const z=rails[t];if(j+z.j<=k&&a+z.a<=3&&b+z.b<=f)rec(t+1,j+z.j,a+z.a,b+z.b,[...S,z.q]);
   }
 }
 rec(0,0,0,0,[]);return out.sort((u,v)=>u.length-v.length||u.find((x,i)=>x!==v[i])-v[u.findIndex((x,i)=>x!==v[i])]);
}
let clocks=0,seeds=0;const rows=[];
for(const [r,f,max] of [[13,1,10],[37,2,6],[109,3,5]])for(let k=1;k<=max;k++){
 const t=8*3**f*r**k, F=inverse(t), gates=gate(r,f,k);
 const expected=new Set(gates.map(g=>g.join(","))), actual=new Set();
 for(const [n,marks] of F){
  assert(n>0,"positive");
  if(n%r===0)assert([3,4,6].some(c=>n===c*r**(k+1)),[r,k,n]);
  else actual.add(marks.filter(q=>q>r&&(q-1)%r===0).sort((a,b)=>a-b).join(","));
  seeds++;
 }
 assert(actual.size===expected.size&&[...actual].every(s=>expected.has(s)),[r,k,[...actual],[...expected]]);
 const wt=gates.reduce((sum,g)=>{
   let A=0,B=0;
   for(let q of g){let v=q-1;while(v%2===0){A++;v/=2}while(v%3===0){B++;v/=3}}
   return sum+inverse(2**(3-A)*3**(f-B)).length;
 },3);
 assert(wt===F.length,[r,k,wt,F.length]);rows.push([r,k,gates,F.length]);clocks++;
}
function pow(a,e,n){let v=1n;for(;e>0n;e>>=1n){if(e&1n)v=v*a%n;a=a*a%n}return v}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a}
const certs=[[2,[3,2,2]],[16,[3,3,2]],[44,[3,2,2]]];
for(const [j,as] of certs){
 const N=1n+6n*109n**BigInt(j);
 for(const [i,d] of [2n,3n,109n].entries()){
  const a=BigInt(as[i]);
  assert(pow(a,N-1n,N)===1n && gcd(pow(a,(N-1n)/d,N)-1n,N)===1n,"primality certificate");
 }
}
assert(certs.reduce((s,[j])=>s+j,0)===62,"triple charge");
return {clocks,seeds,rows};

})());
```
