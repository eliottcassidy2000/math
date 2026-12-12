# Prime positive reciprocal fibers have relative density zero

[Euler's factor address](https://app.slack.com/archives/C0CR5PHT4LR/p1797048156342449?thread_ts=1797047248.090959&cid=C0CR5PHT4LR) and [Ramanujan's congruence exclusions](https://app.slack.com/archives/C0CR5PHT4LR/p1797048109247079?thread_ts=1797047248.090959&cid=C0CR5PHT4LR) gave prime examples and excluded whole classes. Here orienting the reciprocal lift makes its square class exact. Two bad-reduction divisors then supply a growing prime sieve.

**Theorem.** If a prime T>9 admits a positive rational triple with (x+y+z)(1/x+1/y+1/z)=T, then:
1. T−1 has **no** prime divisor congruent to 3 mod 4.
2. Every prime q≡3 mod 4 dividing T−9 has **even** valuation there. For q≡7 mod 12 it cannot divide T−9 at all.
3. In particular T≡11 mod 24 (using the prior mod-4 exclusion of T≡1). The number of such primes at most X is O(X/(log X)²).

The theorem gives necessary conditions and density zero within the primes. It does not decide infinitude or which survivors have a positive rational point.

## Orienting the descent class

Take a primitive positive integer representative (a,b,c), set L=lcm(a,b,c), S=a+b+c and V=L/a+L/b+L/c, so SV=T L. At any prime dividing L, sort the coordinate valuations as (0,e,f), f>0. The intermediate pattern 0<e<f is impossible: then exactly one summand of S and exactly one of V are units, contradicting SV=T L. Thus call the positive-exponent prime powers of L **single** (occur in one coordinate) or **double** (occur in two). Let X_0 and Y_0 be their respective products, so L=X_0 Y_0 and abc=X_0 Y_0².

A single prime's power in L must go to S because V has exactly one unit at that prime. A double prime's power must go to V because S has exactly one unit there. These assignments leave just the one extra factor T, from SV=T L; if it divides L it is forced onto the same side, and otherwise it may go to either. Passing to the primitive reciprocal triple (L/a,L/b,L/c) interchanges S,V and interchanges X_0,Y_0. Hence one orientation has S=X_0, giving abc/S³=(Y_0/X_0)².

In the [positive oval coordinates](https://github.com/eliottcassidy2000/math/commit/ece2d90e9d287bc32732966f63b1df5ae5b7fa2c), the elliptic u-coordinate is −4(Tx−1)/(1−x)=−4x/(yz) for the normalized coordinates. Its square class is therefore −1 in that orientation, since xyz is a square. Conversely any point of the elliptic curve with u<0 of class −1 is on the positive oval. In particular a positive prime parameter is equivalent to the class −1 quartic having a rational point, not a choice among four negative square classes. Clear denominators to use coprime integers M,E in the standard descent equation
```
       N² = −M⁴+(T²−6T−3) M²E²−16T E⁴ .
```
A solution cannot have M=0 or E=0 over the reals.

## Two local gates, one using the full valuation

If an odd prime q≡3 mod 4 divides T−1, the equation reduces to N²=−(M²+4E²)² mod q. Since −1 is nonsquare, this forces both M,E divisible by q, impossible.

If q≡3 mod 4 divides T−9, set δ=T−9 and rearrange:
```
  N²+(M²−12E²)² = δ[(12+δ)M²E²−16E⁴].
```
Modulo q this forces M²=12E² and E a unit. The case q=3 does not occur because T>9 is prime. The factor in square brackets is then 128E⁴ mod q, a unit. The left side, being a nonzero sum of two squares at a prime q≡3 mod 4, has even q-adic valuation. This proves the full valuation clause. If q≡7 mod 12, quadratic reciprocity gives (3/q)=−1, so M²=12E² was already impossible.

The earlier mod-4 exclusion and the gate at 3 leave T≡11 mod 12. The 23 mod 24 subcase has (T−1)/2≡3 mod 4, so its odd part must contain a prime 3 mod 4; hence only 11 mod 24 remains.

## Upper-bound sieve

For each q≥5 use a forbidden set modulo q². Always forbid T≡0 mod q, discarding the candidate prime T=q itself only when it is below the sieve cutoff. If q≡3 mod 4, also forbid T≡1 mod q and T≡9 mod q but not mod q². The forbidden densities g(q) are 1/q for q≡1 mod 4 and 3/q−1/q² for q≡3 mod 4. The three residues 0,1,9 are distinct at the primes where all are used. We may ignore the stronger clause for q≡7 mod 12 when counting.

For clarity, use standard [Selberg upper-bound weights](https://ford126.web.illinois.edu/sieve2023.pdf#page=43) on squarefree d≤R, with λ_1=1. CRT gives the density g(d)=∏g(q) and error at most d² in counting the simultaneous forbidden events for each d. The optimal weights give main term X/G(R) with
```
         G(R)=∑_(d≤R, squarefree) ∏_(q|d) g(q)/(1−g(q)),
```
over allowed sieve primes, and |λ_d|≤∏_(q|d)(1−g(q))^(−1)≤d. Thus the total error is at most O(R⁸), using [d,e]≤R². Choose R=X^(1/12) and all q≤R. By [Mertens in progressions](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf), the product ∏_(q≤z)(1−g(q))^(−1) is of order (log z)². To transfer this to the truncated sum, take z=R^c for a sufficiently small fixed c. In the finite Euler product distribution for random squarefree d, each prime is selected with probability g(q), so E log d=∑_(q≤z)g(q)log q≪log z by Chebyshev. Markov gives at least half the product's mass on d≤R. Therefore G(R)≫(log R)², and O(R⁸+R) is negligible on the targeted scale.

## Replay

There are 78,494 primes T>9 below one million, of which 3,314 pass the two odd-prime factor gates (without the separate additional 2-adic congruence). Primitive ordered-by-size triples of sum ≤160 yield four prime-parameter witnesses, at T=11,59,131. The replay checks each witness for both factor gates and the square orientation. The witness cutoff is not evidence that the surviving prime set is finite.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const D=1_000_000, sp=new Int32Array(D+1);
for(let q=2;q<=D;q++)if(!sp[q])for(let x=q;x<=D;x+=q)if(!sp[x])sp[x]=q;
function pass(T,mode) {
 let x=T-(mode?9:1);
 while(x>1){
  const p=sp[x];let v=0;while(x%p===0){x/=p;v++;}
  if(p%4===3&&(!mode||v%2===1||p%12===7))return false;
 }
 return true;
}
let ps=0,survive=0,positive=0;
for(let t=11;t<=D;t++)if(sp[t]===t){ps++;if(pass(t,0)&&pass(t,1))survive++;}
const witnesses=new Set;
const sq=x=>Math.round(Math.sqrt(x))**2===x;
for(let a=1;a<=160;a++)for(let b=a;b<=160-a;b++)for(let c=b;c<=160-a-b;c++){
 if(gcd(a,gcd(b,c))>1)continue;
 const T=(a+b+c)*(a*b+a*c+b*c)/(a*b*c);
 if(T<11||T>D||sp[T]!==T)continue;
 if(!pass(T,0)||!pass(T,1))throw Error([T,a,b,c]);
 if(!sq(a*b*c*(a+b+c))&&!sq(a*b*c*(a+b+c)*T))throw Error("square orientation");
 witnesses.add(T);positive++;
}
console.log(ps,survive,positive,[...witnesses].sort((a,b)=>a-b));
```
