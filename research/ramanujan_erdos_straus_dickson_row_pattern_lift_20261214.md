# Dickson lifts a whole finite Erdős–Straus row pattern

The [billion-range census](https://github.com/eliottcassidy2000/math/commit/e7960718f3985a04ec8f97a9f38d7e177e824c63) finds primes whose least first denominator has residual 63 or 83. The [common blind-phase theorem](https://github.com/eliottcassidy2000/math/commit/b681b88fcd74c58e1da0bbedf037f15234374fe9) can force all rows in a finite bank to miss conditionally. Here one can instead **freeze any actual finite pattern**, including designated successes or mixed-box failures, without making it all-square.

## Exact pattern lift

Let p₀≡1 mod 4 be prime, and let M be a set of positive offsets a≡3 mod 4 with a<p₀. Let B be any fixed progression modulus prime to p₀ (e.g. 840 for the hard class). Write xₐ=(p₀+a)/4 and choose
```
L = lcm(B, 4, { a(p₀+a) : a in M }).
P(t) = p₀ + L t.
Tₐ(t) = 1 + (L/(p₀+a)) t.
```
For every prime P(t) on that progression the new first denominator is xₐ Tₐ(t), and Tₐ(t)≡1 mod a. Also P(t)≡p₀ mod a. The exact [fixed-row quotient test](https://github.com/eliottcassidy2000/math/commit/e7960718f3985a04ec8f97a9f38d7e177e824c63) checks whether a ratio of two divisors of that first denominator is −1, −P(t), or −1/P(t) modulo a. Consequently an originally successful row stays successful on the entire prime progression: the old factors are still present and the targets have not moved.

For each originally unsuccessful row, impose that Tₐ(t) itself be prime. Multiplying by this prime introduces only a residue-1 factor copy, so the complete divisor quotient set is unchanged and the row still fails. This argument allows composite offsets, since all factors in use are units modulo a (which follows from a<p₀ and P(t)≡p₀ mod a).

The simultaneous system of P and the Tₐ required for failures is **admissible** in [Dickson's prime-tuple sense](https://pure.mpg.de/rest/items/item_3120569_5/component/file_3120570/content). For every testing prime other than p₀ take t=0. At p₀ the slope L is nonzero modulo p₀ because every a is smaller than p₀, and no p₀ divides p₀+a or B. Thus P and each Tₐ exclude at most one value of t. There are at most one plus the number of positive offsets ≡3 mod 4 below p₀, strictly fewer than p₀, so some t survives. The forms are distinct and nonproportional: the T forms have constant 1 and distinct slopes, and a T can be proportional to P only if a=0. Hence Dickson gives infinitely many prime inputs with the full pattern. Only failures require new primality conditions; the selected successes are unconditional on the progression.

In particular if p₀ has least residual A<p₀, take M={3,7,…,A}. Then the lifted inputs have least residual exactly A. The three finite seeds p₀=171348241, 287567281, 651412441 induce respective least residuals 63, 83, 83 and admissible tuples with 16, 21, 21 forms, including P. Their progression moduli have 117, 164, 169 digits, and t=1 works at the one exceptional testing prime p₀ in all three. The replay independently checks the three seeds and these local calculations.

## Every eligible prime residual has a conditional infinite family, without a seed search

Fix a prime q≡3 mod 4, q≥11. Let L₀ be the lcm of 840 and every a(a+1) for 3≤a<q, a≡3 mod 4. This L₀ is coprime to q. Write P=1+L₀ n, and choose the unique n₀ mod q giving P≡−1 mod q; let n=n₀+qt. For each lower a the denominator is ((a+1)/4)·Tₐ, where Tₐ=1+L₀ n/(a+1). The factors of (a+1)/4 are Jacobi positive modulo a by the [blind-phase reciprocity argument](https://github.com/eliottcassidy2000/math/commit/b681b88fcd74c58e1da0bbedf037f15234374fe9), and Tₐ≡1 mod a. Thus simultaneous primality of P and the lower Tₐ makes every lower row fail. For testing primes ℓ≠q take t giving n≡0 mod ℓ. At q, P≡−1 and Tₐ≡(a−1)/(a+1), all nonzero. The system is admissible. At row q the side target −P is 1, and an explicit decomposition is
```
x=(P+q)/4,   y=x(P+1)/q,   z=P y.
```
Thus every prime q≡3 mod 4, q≥11, occurs infinitely often as the *least* residual on the hard progression if Dickson holds. This complements the seed-lift for composite residuals. It does not predict a counterexample to Erdős–Straus, since each input here has a displayed successful row. Infinitude of the specified failures is conditional; the finite census and every local admissibility check are unconditional.

## Replay

```js
const rows=[171348241n,287567281n,651412441n], limits=[63,83,83];
const gcd=(a,b)=>b?gcd(b,a%b):a, lcm=(a,b)=>a/gcd(a,b)*b;
const isprime=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2;};
function passes(p,m){let x=(p+m)/4,S=new Set([1]);for(let p=2;p*p<=x;p++)while(x%p===0){x/=p;S=new Set([...S,...[...S].map(u=>u*p%m)]);}
 if(x>1)S=new Set([...S,...[...S].map(u=>u*x%m)]);
 return [...S].some(t=>S.has((m-t)%m)||S.has((m-p%m)*t%m));
}
const out=[];
for(let i=0;i<rows.length;i++){const p=rows[i],A=limits[i],V=Array.from({length:(A+1)/4},(_,j)=>3+4*j);
 if(!isprime(Number(p))||p%840n!==1n||V.find(m=>passes(Number(p),m))!==A)throw Error('seed');
 const L=V.reduce((c,a)=>lcm(c,(p+BigInt(a))*BigInt(a)),840n);
 const slopes=V.filter(a=>a<A).map(a=>L/(p+BigInt(a)));
 if(gcd(L,p)!==1n||new Set(slopes.map(String)).size!==slopes.length||slopes.some(b=>p*b===L))throw Error('tuple');
 for(const a of V)if(L%(p+BigInt(a))||L/(p+BigInt(a))%BigInt(a))throw Error('row lift');
 let t=1n;while(slopes.some(b=>(1n+b*t)%p===0n))t++;
 if(t%p===0n)throw Error('local witness');
 out.push([Number(p),A,1+slopes.length,L.toString().length,Number(t)]);
}

if(JSON.stringify(out)!==JSON.stringify([[171348241,63,16,117,1],[287567281,83,21,164,1],[651412441,83,21,169,1]]))throw Error('witnesses');
console.log(out);
```
