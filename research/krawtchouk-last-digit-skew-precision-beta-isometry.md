# The skew-precision Krawtchouk pair at the digit boundary

The [low-degree two-probe theorem](https://github.com/eliottcassidy2000/math/blob/79d913ad0cc255b66e0be561d48f898c73181924/research/littlewood-krawtchouk-consecutive-pair-all-padics.md) stops at degrees p−2,p−1. The next pair p−1,p has a one-digit precision offset. It gives a bijective p-adic isometry on each low-sum disk, not merely a common-zero test.

Write K_i(a,b)=[z^i](1−z)^a(1+z)^b, so a=j and b=m−j in the shell. Let a₀,b₀ be the least digits modulo the odd prime p. On each disk (a₀,b₀)+p Z_p² with a₀+b₀<p−1, the map (a,b) ↦ (K_(p−1), p K_p) is a bijective isometry onto p Z_p² in the maximum norm. Equivalently it gives bijections at every finite precision. This uses calibrated coefficients, not the dual shell sums with potentially nonunit normalizing factors.

**Common blindness.** For e≥1, K_(p−1)=0 mod p^e and K_p=0 mod p^(e−1) iff the least residues of a,b modulo p^e have sum <p−1. If K_p is taken at equal precision p^e, there is one additional condition: the next exponent digits are equal. They do not have to vanish. Given m=M p^e+s, the skew-precision count is zero if s≥p−1, and otherwise (s+1)(M+1). At equal precision, replace M+1 by the number of q in [0,M] with 2q≡M mod p.

## Proof: the determinant is a unit beta integral

Shift (a,b) by p^k(A,B), k≥1. Below degree p the change modulo p^(k+1) is p^k f(A L_-+B L_+), where f=(1−z)^a₀(1+z)^b₀, L_-=−sum(z^i/i), and L_+=sum((-1)^(i−1) z^i/i), the sums over 1≤i<p. Expand both binomial shifts to prove this: their lower nonconstant coefficients are multiples of p^k, and the original base series modulo p agrees with f in these degrees. At degree p the change modulo p^k is exactly p^(k−1)(B−A), using binom(p^k,p)/p^(k−1)≡1 mod p. All lower nonconstant contributions to that coefficient are already multiples of p^k.

The next-digit lift matrix for the two scaled reads is [[α,β],[-1,1]], where α and β are the coefficients at z^(p−1) in f L_- and f L_+. Its determinant is α+β. The even coefficients of L_-+L_+ are −2/i and the odd ones vanish, so the determinant is 2 sum_(l even) f_l/(l+1). On a low-sum disk deg f≤p−2, all denominators are units. The determinant is precisely the reduction of the integral of f over [−1,1]. Substitute z=2t−1 and integrate by parts: the result is 2^(a₀+b₀+1) a₀! b₀!/(a₀+b₀+1)!, a unit.

A differing digit thus remains differing, and any pair of output digits has a unique lift. The disk's base input (a₀,b₀) maps to zero exactly. Outside the disks, the [boundary Hasse-derivative test](https://github.com/eliottcassidy2000/math/blob/c18ebd61fddbe3f424506e4221a71ebd0a396ced/research/littlewood-krawtchouk-two-probe-all-digit-thresholds.md) rules out K_(p−1)=0 already mod p. Together these prove the skew test. The next digit of K_p, at a skew-blind input, is the difference of the next exponent digits, proving the equal-precision condition. When s<p−1, the low digits split s in s+1 ways with no carry, and the high parts q and M−q give the stated count.

The low-sum hypothesis matters. At p=7 the disk (2,4) is singular: the equal change (2,4)→(9,11) changes K_6 by -49 and 7K_7 by -1176, both divisible by 49. This says nothing about actual prime gaps or the prime-2 wall.

```js
const K=function(a,b,d){function bin(n,k){let t=1n;for(let i=1;i<=k;i++)t=t*BigInt(n-i+1)/BigInt(i);return k>n?0n:t;}let v=0n;for(let i=0;i<=d;i++)v+=(-1n)**BigInt(i)*bin(a,i)*bin(b,d-i);return v;};
const mod=(x,m)=>(x%m+m)%m;
let count=0,cells=0;
for(const p of [3,5,7,11,13])for(let e=1;e<=3;e++){
 const P=p**e;
 for(let q=0;q<550;q++){
  const a=(23*q*q+223*q+137)%(P*p), b=(51*q*q+71*q+103)%(P*p);
  const low=a%P+b%P<p-1, A=K(a,b,p-1),B=K(a,b,p);
  if((A%BigInt(P)===0n&&B%BigInt(P/p)===0n)!==low)throw Error('skew');
  if((A%BigInt(P)===0n&&B%BigInt(P)===0n)!==(low&&Math.floor(a/P)%p===Math.floor(b/P)%p))throw Error('equal');
  count++;
 }
 for(let x=0;x<80;x++){
  const a=(3*x*x+2*x+1)%P,b=(11*x*x+5*x+2)%P;
  if(a%p+b%p>=p-1)continue;
  const seen=new Set(),Q=BigInt(P*p);
  for(let i=0;i<p;i++)for(let j=0;j<p;j++){
   const A=a+P*i,B=b+P*j;
   seen.add([mod(K(A,B,p-1),Q),mod(BigInt(p)*K(A,B,p),Q)].join());
  }
  if(seen.size!==p*p)throw Error('lift');
  cells++;
 }
}
if(count!==8250||cells!==627)throw Error('census');
if((K(9,11,6)-K(2,4,6))%49n!==0n||(7n*(K(9,11,7)-K(2,4,7)))%49n!==0n)throw Error('singular control');
```
