# The nested Mersenne overlap: an exact clock and a certified density for the −2 test

For the signed companion to [Erdős #1209(iii)(d)](https://www.erdosproblems.com/1209), put \(M_k=2^k-1\) and \(N_k=2^{M_k}-1\), so the translate at shift \(-2\) is \(2N_k\) for \(k\ge1\). The [signed-shift result](https://github.com/eliottcassidy2000/math/commit/239a47fb1cbf087fab3381fb2caf48a3730af250) showed positive density of odd times avoiding a sufficient obstruction. Here that test is made exact for the overlap and its density is confined to a certified interval:
\[
\gcd(M_k,N_k)=2^{\gcd(k,M_k)}-1,\qquad
0.933<\operatorname{dens}_{k\ {\rm odd}}\{\gcd(M_k,N_k)=1\}<0.9425.
\]
Every unclean time certifies a square in \(N_k\). At a clean time the only remaining squared primes are Wieferich to base 2. This does not prove squarefreeness infinitely often for either sign, and the negative shift is not a candidate for the natural-number shift question.

## What the overlap sees exactly

The identity is the Euclidean identity \(\gcd(2^s-1,2^t-1)=2^{\gcd(s,t)}-1\) at \((s,t)=(k,M_k)\). To see the multiplicities, for each odd prime \(p\) write \(r_p=\operatorname{ord}_p(2)\) and \(w_p=v_p(2^{p-1}-1)\). If \(r_p\nmid M_k\) then \(p\nmid N_k\); otherwise
\[
v_p(N_k)=w_p+v_p(M_k).
\]
Indeed \(2^{r_p}-1\) has valuation \(w_p\), since the exponent quotient \((p-1)/r_p\) is prime to \(p\). Apply odd-prime exponent lifting again at exponent \(M_k/r_p\), and use \(p\nmid r_p\). Thus the overlap primes force squares, and for a prime outside the overlap a square occurs exactly when \(r_p\mid M_k\) and \(w_p\ge2\). This is a partition of the actual squared-prime divisors, not a model. For the plus sign, common primes are impossible at odd \(k\): \(p\mid M_k\) would force \(r_p\mid k\) odd, while \(2^{M_k}=-1\bmod p\) needs an even order.

The overlap is nontrivial exactly at multiples of some \(p h_p\) with \(p\) an odd prime, \(h_p=\operatorname{ord}_p(2)\), and \(h_p\) odd: \(p\mid\gcd(k,M_k)\) means \(p\mid k\) and \(h_p\mid k\), with \((p,h_p)=1\). Such \(p\) is at least 7 and \(h_p\) at least 3, so the first odd failure is at \(k=21\). Here \(\gcd(21,M_{21})=7\) and the overlap is exactly \(127\). The exact valuation of \(127\) in \(N_{21}\) is two (also checked in the replay). More generally, on every multiple of \(p h_p\), all prime powers of \(2^p-1\) occur at least twice to their original exponent: for \(q\mid 2^p-1\) we have \(r_q=p\), \(q\mid M_k\) to at least its valuation in \(2^p-1\), and \(p\mid M_k\). So \((2^p-1)^2\mid N_k\).

## All-prime density certificate

In a dyadic segment \(B<p\le2B\) (\(B\) integral), split at an order threshold \(H\). For a fixed \(h\le H\), primes with order \(h\) all divide \(2^h-1\), so there are at most \(h\log 2/\log B\) of them. Their summed reciprocals \(1/(p h)\), summed again over \(h\le H\), are at most \(H\log 2/(B\log B)\). For the long orders use at most \(B\) integers in the segment and \(1/(p h)\le1/(BH)\). The choice \(H=\sqrt{B\log B/\log 2}\) gives the segment bound \(2\sqrt{\log 2/(B\log B)}\), hence
\[
\sum_{p>Y,\ h_p\ {\rm odd}}\frac1{p h_p}
\le \frac{2}{1-1/\sqrt{2}}\sqrt{\frac{\log 2}{Y\log Y}}.
\]
This controls actual integer densities: among the first \(J\) odd numbers, a modulus \(c\) hits at most \(2J/c\) of them (and none if \(c>2J-1\)). The reciprocal tail therefore vanishes uniformly in \(J\), while every finite sieve is periodic. For each finite cutoff the density removed among odd times is at most the sum of the reciprocals of the odd moduli. Pass to the density limit to retain that same bound for all primes.

At \(Y=10^6\) the head sum is at most \(65316546653/10^{12}\) by summing each reciprocal rounded *up* in integer arithmetic. Since \(10^6>2^{19}\), the tail is less than \(7/(1000\sqrt{19})\). Their sum is less than \(0.067\). This gives the lower bound on clean times. For the upper bound, the three actual moduli \(21,155,253\) are pairwise coprime. Just those three give the upper bound \((20/21)(154/155)(252/253)=0.9424964936\ldots\). These bounds quantify only the ordinary overlap layer. The other layer has an outer Wieferich prime with an independent order constraint and is not discarded by this estimate.

## Replay

The code certifies the finite reciprocal sum, checks the overlap at 6,001 odd times (and directly via the outer modular exponent at 100 of those times), and tests the squared-prime classification on 39,882 pairs. In the Number modular exponentiation, every integer product is below \(10^{12}<2^{53}\), so the arithmetic there is exact. Reciprocal rounding and the large-modulus tests use BigInt.

```js
const gcd=(a,b)=>b===0n?a:gcd(b,a%b);
function mp(a,n,m){let z=1n;for(;n;n>>=1n,a=a*a%m)if(n&1n)z=z*a%m;return z;}
const check=x=>{if(!x)throw Error("failed");};
const Y=1000000, sp=new Int32Array(Y+1), ps=[];
for(let p=2;p<=Y;p++)if(!sp[p]){sp[p]=p;ps.push(p);if(p*p<=Y)for(let j=p*p;j<=Y;j+=p)if(!sp[j])sp[j]=p;}
function mv(n,m){let z=1,a=2;for(;n;n=Math.floor(n/2),a=a*a%m)if(n%2)z=z*a%m;return z;}
function ord(p){let t=p-1,j=t;while(j>1){const a=sp[j];while(j%a===0)j/=a;while(t%a===0&&mv(t/a,p)===1)t/=a;}return t;}
const clocks=[],D=1000000000000n;
let upper=0n, lower=0n;
for(const p of ps.slice(1)){const h=ord(p);if(h%2===0)continue;const c=BigInt(p)*BigInt(h);clocks.push([p,h,Number(c)]);lower+=D/c;upper+=(D+c-1n)/c;}
const short=new Uint8Array(12002);for(const [p,h,c] of clocks)for(let k=c;k<short.length;k+=c)short[k]=1;
let gcdTests=0, valuationTests=0;
for(let k=1;k<=12001;k+=2){
 const K=BigInt(k),M=(1n<<K)-1n,g=gcd(K,M),G=(1n<<g)-1n;
 check(gcd(M,(1n<<(M%K))-1n)===G);
 check((G>1n)===Boolean(short[k]));
 if(k<=199)check(gcd(M,mp(2n,M,M)-1n)===G||M===1n);
 gcdTests++;
 if(k>101)continue;
 for(const p of ps){if(p===2)continue;if(p>6000)break;
  const P=BigInt(p),w=mp(2n,P-1n,P*P)===1n;
  const hit=M%BigInt(ord(p))===0n;
  check((mp(2n,M,P*P)===1n)===(hit&&(w||M%P===0n)));
  check((G%P===0n)===(hit&&M%P===0n));
  valuationTests++;
 }
}
const M21=(1n<<21n)-1n;
check(mp(2n,M21,127n**2n)===1n&&mp(2n,M21,127n**3n)!==1n);
console.log({gcdTests,valuationTests,clocks:clocks.length,lower:String(lower),upper:String(upper),firstClocks:clocks.filter(a=>a[2]<300).sort((a,b)=>a[2]-b[2])});
```
