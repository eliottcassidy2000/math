# First unfolded relay for 3,162,011, and the cheaper two-prime read

Continue [the 3,162,011 relay](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-pell-3162011-first-unfolded-relay-for-37643.md) for the fixed sharp Collatz square-join pair. The first fine digit at q=3,162,011 is read without folding by **94,860,329**. Two smaller primes, **6,324,023 and 31,620,109**, also determine the digit jointly, although neither can do so alone. These assertions hold on every allowed rung with the previous coarse anchors and the signed branch fixed.

Use U=5+2√6, S=6+√6 and H=1998312918·37643, so the coarse guards fix e mod H. At q the order of U is 790503, and U^790503=(1,4924063763827) mod q². The second entry has valuation 1. The prior unfolded-relay test implies both coordinates of SU^e are units at q on every allowed coarse coset (a zero coordinate would make the point equal to its signed conjugate). Thus at fixed coarse marks the first fine seed digit is a bijective affine function of e mod q.

## Smaller clocks all fold, but at different centers

Let p be a good prime and o the order of U mod p. A relay requires q|o and hence p≡±1 mod q. The qualifying primes up to the first unfolded one are exactly:
```
p          o          gcd(o,H)    reflection center (mod q)
6324023    3162011    1           275250
31620109   15810055   1           887148
82212287   41106143   1           1175883
94860329   18972066   6           none on any of the six cosets
```
Put R=conjugate(S)/S=(7−2√6)/5. Equal square reads imply the points differ by a sign, conjugation, or both. A common sign always preserves e mod q. At each of the first three primes o is odd, and −R=U^c for the exponent c in the replay. Since gcd(o,H)=1, the coarse constraints permit the reflected exponent e'=c−e mod o; it gives an actual collision for distinct q digits except at the fixed point. For the first two primes, the reflection centers mod q differ. Thus any collision between different q digits in one read is excluded by the other. Both smaller primes can of course be evaluated on the *same seed*, with no shifted probe or change of orbit.

At the winner let d=o/gcd(o,H)=q. The conjugation test on a coset representative a is whether (R U^(−2a))^d is ±1. The second coordinate is nonzero for all six representatives. The remaining sign never changes e mod q, and the restricted return subgroup has exactly q states, hence injectivity on each fixed coarse coset.

The four-class height census still applies: prescribed coarse anchors leave e on arithmetic progressions, and q is prime to their periods. Every fine digit therefore occurs for actual seeds arbitrarily far out, with both first meetings unchanged. This is a property of the fixed Pell witness family, not a bound on general Collatz trajectories.

```js
const q=3162011n,H=1998312918n*37643n, max=94860329n,U=[5n,2n];
const mod=(x,p)=>(x%p+p)%p;
const mul=([a,b],[c,d],p)=>[mod(a*c+6n*b*d,p),mod(a*d+b*c,p)];
const pw=(x,e,p)=>{let r=[1n,0n];for(;e;e>>=1n,x=mul(x,x,p))if(e&1n)r=mul(r,x,p);return r;};
const gcd=(a,b)=>b?gcd(b,a%b):a;
function fac(n){let a=[];for(let i=2n;i*i<=n;i++)if(n%i===0n){a.push(i);while(n%i===0n)n/=i;}if(n>1n)a.push(n);return a;}
const ok=(x)=>{if(!x)throw Error("certificate");};
const out=[];
for(let m=2n;m*q-1n<=max;m+=2n)for(let s of [-1n,1n]){
 const p=m*q+s;if(p>max||fac(p)[0]!==p)continue;
 let o=p+(pw([6n,0n],(p-1n)/2n,p)[0]===1n?-1n:1n);
 for(let f of fac(o))while(o%f===0n&&pw(U,o/f,p).join()==="1,0")o/=f;
 if(o%q===0n)out.push([p,o,gcd(o,H)].join(":"));
}
ok(out.join(";")==="6324023:3162011:1;31620109:15810055:1;82212287:41106143:1;94860329:18972066:6");
for(const [p,c,r] of [[6324023n,275250n,275250n],[31620109n,10373181n,887148n],[82212287n,16985938n,1175883n]]){
 const A=mul([-7n,2n],pw([5n,0n],p-2n,p),p);
 ok(pw(U,c,p).join()===A.join()&&c%q===r);
}
const R=mul([7n,-2n],pw([5n,0n],max-2n,max),max);
for(let a=0n;a<6n;a++)ok(pw(mul(R,pw(U,18972066n-2n*a,max),max),q,max)[1]!==0n);
ok(pw(U,790503n,q*q).join()==="1,4924063763827"&&4924063763827n%q===0n&&4924063763827n%(q*q)!==0n);
```
