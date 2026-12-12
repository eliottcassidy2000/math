# Arbitrarily many empty Hasse windows for the first Paley torsion collision

Let B=2^r. A hidden next B-torsion layer between two equal-trace Paley quartets requires at least one curve with full rational E[B]. Its field order q must satisfy q≡1 mod B by the Weil pairing, and its point count must equal mB² for some positive integer m. These are the necessary conditions used in [Fermat's first-prime criterion](https://github.com/eliottcassidy2000/math/commit/dda5ed05431a1cd8a53052f7ada55400a9bed5f5) and [Lagrange's 64-torsion minimum](https://github.com/eliottcassidy2000/math/commit/bfde9d0a1f811d9469dce8982464f5a3f1844a52). This note constructs **infinitely many depths with any prescribed number of initial empty windows**, even allowing prime-power fields. In particular the first feasible field divided by B² is unbounded, and along a subsequence is at least a constant times log r.

## The exact integer window

Write q=mB²+jB+1 with j integral. Hasse for the target mB² is equivalent to
```
(2+jB)² ≤ 4q    ⇔    j² ≤ 4m.
```
Thus there is no floating-point endpoint issue, and the list of possible j in window m is independent of B.

At m=1 the j=±2 entries are (B±1)², so never prime. The center can be prime only when r is a power of two (otherwise factor 2^(2r)+1). For j=1, B²+B+1 is divisible by 3 at even r, and primality also requires r to be a power of 3: if r=3^a s with gcd(s,3)=1 and s>1, the third cyclotomic polynomial at 2^(3^a) is a proper divisor. For j=−1, B²−B+1 is divisible by 3 at odd r. At even r, write r=2^a3^b s with gcd(s,6)=1; if s>1 the sixth cyclotomic polynomial at 2^(2^a3^b) is a proper divisor. The divisibility follows because raising a primitive third or sixth root to s permutes such roots. These are necessary conditions, not primality assertions. Consequently a density-one set of depths has **no prime field in the first window**, even before testing curves. Prime powers are covered by the following different construction.

## A single progression blanks the first W windows

Fix W≥1. For 1≤m≤W and j²≤4m, put f_{m,j}(x)=mx²+jx+1 and c_{m,j}=f_{m,j}(4). Every c is odd and greater than one: f_{m,j}(4)≥(4√m−1)²≥9. Let M be the square of the least common multiple of all these c, and let P be any common period of 2 modulo M, for example its multiplicative order. For every r≡2 mod P with r>2, B≡4 mod c² for all the pairs. Hence
```
f_{m,j}(B) ≡ c (mod c²).
```
Therefore f_{m,j}(B)=c·u with u≡1 mod c. Also u>1, since f is strictly increasing for x≥4. The two nontrivial factors are coprime, which rules out **all prime powers**, even when c itself happens to be prime. A single depth progression works simultaneously for the entire list.

If a feasible field occurs at that depth, it has m≥W+1 and its order is at least (B√(W+1)−1)². This is an exclusion before attempting any isogeny or Paley embedding. By the first-prime criterion or the fixed-trace ladder at primes in a suitable progression, qualifying fields do exist for each fixed depth; the statement is about how far the first one can be forced from B².

## A logarithmic subsequence bound

Take K the smallest power of two ≥25W. Each c≤16W+8√W+1≤25W, and M divides lcm(1,…,K)². To bound the latter lcm, for powers of two 2n the quotient lcm(1,…,2n)/lcm(1,…,n) divides the central binomial coefficient: every prime whose next power first crosses n enters the quotient once, and that power contributes one to the binomial valuation. Iteration gives log lcm(1,…,K)≤2K log 2. Take r_W=2+ord_M(2), using the least period. Then log r_W=O(W), since ord_M(2)≤M. Also r_W→∞ as W grows, since M→∞ and M divides 2^(r_W−2)−1. The preceding exclusion yields first-feasible-order/B² ≫ log r_W on an unbounded subsequence. This gives no typical-depth estimate or general upper bound.

As small controls, the first eligible prime windows for r=3,…,12 have indices 1,1,2,3,3,1,1,3,3,2. The first four exact primes are 73, 241, 2017, 12097, while r=8 returns 65537. The script below checks both these scans and simultaneous modular certificates for several W without constructing B at the huge depths of those progressions.

## Archive ledger

- [March Eisenstein cyclotomic calculation](https://github.com/eliottcassidy2000/math/commit/27aa4ea360b3111f7d4356e08eb1042b5e501149): the sixth cyclotomic expression reappears literally in the j=−1 slot; it gives a divisibility test, not a primality test.
- [June congruence-cover metagraph](https://github.com/eliottcassidy2000/math/commit/203d2cfde3930d6db543c761fa8c04b105eece44): use one common progression for every fiber rather than separate excluded depths; the transfer is the simultaneous modulus M.
- [October prime-power reconstruction](https://github.com/eliottcassidy2000/math/commit/ffb722baadb4b9adc420240125518f2237f37623): forcing a divisor is not enough to eliminate prime powers. Fix its square-modulus remainder to obtain a coprime complementary divisor.

```js
function smallestPrimeInWindows(r,W=100){
 const B=2**r;
 function prime(n){if(n<2||n%2===0)return n===2;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true;}
 let best=null;
 for(let m=1;m<=W;m++){
  const k=Math.floor(Math.sqrt(4*m));
  for(let j=-k;j<=k;j++){const p=m*B*B+j*B+1;if(prime(p)&&(!best||p<best.p))best={r,p,m,j};}
  if(best&&(Math.sqrt(m+1)*B-1)**2>best.p)return best;
 }
 return best;
}
function modPow(b,e,m){let x=1n;for(;e;e>>=1n,b=b*b%m)if(e&1n)x=x*b%m;return x;}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function progression(W){
 const pairs=[];
 for(let m=1;m<=W;m++){const k=Math.floor(Math.sqrt(4*m));for(let j=-k;j<=k;j++)pairs.push([m,j,16*m+4*j+1]);}
 const l=pairs.reduce((L,[,,c])=>L/gcd(L,BigInt(c))*BigInt(c),1n),M=l*l;
 // Use any common multiple of the orders modulo c². Use lcm of the individual φ(c²).
 function phi(n){let t=n,r=n;for(let p=2;p*p<=t;p++)if(t%p===0){while(t%p===0)t/=p;r=r/p*(p-1);}if(t>1)r=r/t*(t-1);return r;}
 const P=pairs.reduce((L,[,,c])=>{const v=BigInt(phi(c*c));return L/gcd(L,v)*v;},1n);
 if(modPow(2n,P,M)!==1n)throw Error("period");
 for(const [m,j,c] of pairs){const d=BigInt(c),B=modPow(2n,2n+P,d*d);if((BigInt(m)*B*B+BigInt(j)*B+1n)%(d*d)!==d)throw Error("remainder");}
 return [W,pairs.length,M.toString(),P.toString()];
}
console.log([3,4,5,6,7,8,9,10,11,12].map(r=>smallestPrimeInWindows(r)));
console.log([1,2,3,4,6,8].map(progression));
```
