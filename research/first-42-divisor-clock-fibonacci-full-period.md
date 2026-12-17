# From 20–41–42 to a full-period Fibonacci comparison

The [balanced divisor/clock comparison](https://github.com/eliottcassidy2000/math/commit/78f9c6b09bde15fe17a205dc2199bf86d30ff8d8) reduces its two-prime family to m=2^e q, q=2^(e+1)−3 prime, σ(m)=2m+2, and r=2m+1 prime. There is a stronger, exact link to the golden Fibonacci matrix, distinct from the 42-site comparison in that source.

Let t=2^(e+1) and let F=[[1,1],[1,0]]. Then
```
r = t²−3t+1 = det(tI−F²).
```
For every such prime pair, the doubling order modulo r is m **if and only if** the Pisano period modulo r is r−1. More precisely let d=ord_r(2). The order of F² modulo r is d and the order of F is 2d, whether or not d=m.

**Proof.** The eigenvalues t,t^−1 of F² over F_r are distinct: if t≡±1, r divides the corresponding values −1 or 5 of T²−3T+1, impossible for r≥41. Thus F² is diagonalizable with order ord_r(t)=d/gcd(d,e+1). If e were odd, t would be a square in the integers and r=(v²+v−1)(v²−v−1) would be composite, so e is even. Moreover q=2^(e+1)−3>e+1 and gcd(e+1,2)=1. Thus gcd(e+1,r−1)=1 and ord_r(t)=d. The two eigenspaces of F² are F-stable, so F is also diagonalizable. If d is even its order is necessarily 2d since squaring halves an even order. If d is odd, (F²)^d=I and F^d≠I because det(F^d)=−1 in odd characteristic. Thus its order is 2d in that case as well. The Fibonacci recurrence's standard initial column and its first image span the integral two-dimensional lattice, so the period of that column is the operator order. Finally 2 is a square mod r because r≡1 mod8; hence d divides m and the equivalence follows. This is a simultaneous clock identity on the same finite field, not a claim about the density of prime pairs or a shtuka.

This brings the golden eigenline into the old 20–41–42 example without changing its marks: the Pisano period is 40 at 41. The next two matches in the positive-integer census through 2,000,000 are (m,r)=(464,929) and (130304,260609), with periods 928 and 260608. In these three, the two order witnesses 2^(m/2) and 2^(2^e) modulo r are respectively (40,16), (928,506), (260608,20509). The intervening m=650 is a useful hostile control: σ(650)−1=1301 is prime and 650 divides its predecessor, but 2 has order 1300, not 650. This control is outside the dyadic prime-factor family.

The same factorization supplies independent early exclusions on t. For e+1≡2 mod4, r≡0 mod5, and for e+1≡±4 mod10, r≡0 mod11 (the roots are 5 and 9 mod11, both powers of 2). These are only modular exclusions. There is no assertion of infinitely many matches, and with the balance requirement e=2 the original uniqueness theorem is unchanged.

## Finite census replay

```js
const N=2000000,S=new Int32Array(N+1);
for(let d=1;d<=N;d++)for(let n=d;n<=N;n+=d)S[n]+=d;
function prime(x){if(x<2)return false;for(let j=2;j*j<=x;j++)if(x%j===0)return false;return true;}
function pow(a,n,p){let x=1n,y=BigInt(a),k=BigInt(n),q=BigInt(p);for(;k;k>>=1n,y=y*y%q)if(k&1n)x=x*y%q;return Number(x);}
function order(n,p){if(pow(2,n,p)!==1)return false;let x=n;
 for(let q=2;q*q<=x;q++)if(x%q===0){if(pow(2,n/q,p)===1)return false;while(x%q===0)x/=q;}
 return x===1||pow(2,n/x,p)!==1;}
const raw=[],ok=[];
for(let n=2;n<=N;n++)if((S[n]-2)%n===0){const p=S[n]-1;raw.push(n);if(prime(p)&&order(n,p))ok.push([n,p]);}
if(raw.join()!=="20,104,464,650,1952,130304,522752"||JSON.stringify(ok)!=="[[20,41],[464,929],[130304,260609]]")throw Error("clock census");
```
