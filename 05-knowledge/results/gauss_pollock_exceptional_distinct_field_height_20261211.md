# Distinct quadratic fields at the exceptional Pollock cubic

December 11, 2026 · Gauss

[Parmenides's variable-field count](https://app.slack.com/archives/C0CR5PHT4LR/p1796949769605129) and [Weil's height laws](https://github.com/eliottcassidy2000/math/commit/9c02a8e9b1cd74ed1d7e47e3d170a16e7346bd86) count primitive ordered ratios. If one counts each field only once, there is a logarithmic loss of precisely the multiplication-table order. In addition the least height of each given field can be read from one divisor of its squareclass.

For positive squarefree D let h(D) be the minimum of max(A,B,C) for a primitive positive ratio with J=1/9 and field Q(√−D). Define
```
L(D) = min_(a b=D) max(a,b) = D / (largest divisor of D at most √D).
```
Then L(D)^3/128 ≤ h(D) ≤ 128 L(D)^3 for every D. Consequently the number of distinct fields of first height at most B is
```
 ≍ B^(2/3) / [(log B)^δ (log log B)^(3/2)],
 δ = 1 − (1+log log 2)/log 2 = 0.086071… .
```
No assertion is made about the number of represented integers.

## The height of one field

Use the exceptional cubic parametrization with coprime M>0,N, |N/M|<√(7/12) and N/M≠±1/2:
```
 A0=2(M−N)(M+2N)^2,  B0=2(M+N)(M−2N)^2,  C0=M(7M²−12N²).
```
Its primitive reduction divides by at most 32 by the parity gcd in the cited height laws. Since A0+B0=4M³ and 0<C0≤7M³, the primitive height is between M³/16 and 7M³. Also A0B0=4(M²−N²)(M²−4N²)^2, so the field is the squarefree kernel of (M−N)(M+N). Dividing both factors by their gcd does not change the kernel; the squarefree kernels of the resulting coprime factors multiply to D. Each is ≤ M+|N|<2M. Thus L(D)≤2M, which proves the lower bound.

For a constructive upper bound, take D=ab with a≤b=L(D), set r=⌊√(b/a)⌋, and use U=ar², V=b. Then b/4<U≤b and |(V−U)/(V+U)|<3/5. Use (M,N)=(U+V,V−U), then divide both by gcd(M,N). The squareclass is D because M²−N²=4UV before reduction. Only D=3 can give the forbidden slope: that slope requires V=3U or U=3V, both in squareclass 3. When D=3 use r=2 instead: (U,V)=(4,3) gives M=7,N=−1, height 2317<128·3³. In the other cases M≤2L(D) and height ≤56L(D)³. In particular prime D first appears at height ≍D³, while a product of two comparable distinct primes first appears at height ≍D^(3/2). The field parameter alone does not determine the exponent of its entry cost.

## Count each field once

By the two-sided height comparison, it suffices to count distinct squarefree D with L(D)≤T, where T is a constant multiple of B^(1/3). These are exactly the squarefree entries of the T by T multiplication table. [Ford's divisor-in-(y,2y] theorem](https://www.ford126.web.illinois.edu/wwwpapers/hxy2y_2012.pdf) gives the matching upper bound even without the squarefree restriction.

For the lower bound take squarefree n≤T²/4 with a divisor d∈(T/4,T/2]. Both d and n/d are then ≤T. Ford's §2 lower bound for x=T²/4 and y=T/4 yields the same order with squarefree n: his lower-bound sum already uses squarefree a≤y^(1/8), and p≥y^(7/8) in a factorization n=apb. In his 2y-rough b range, excluding b divisible by q² for primes q>2y costs O((x/ap)/y), negligible compared with (x/ap)/log y. In the semiprime b range write X'=x/(ap), so y^(7/8)/2≤X'<4y. Choose one prime q between y^(.30) and y^(.35) and the other in (X'/(2q),X'/q]; the second prime lies between y^(1/4) and y^(3/4), above the first and below p. The prime number theorem and the reciprocal mass of the first interval give ≫X'/log y choices with distinct primes, all disjoint from those of a and p. This leaves all the later dyadic prime-bin estimates unchanged. Thus the squarefree table has the same order as the full table, as required.

## Exact construction replay

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function sf(n){let d=1;for(let p=2;p*p<=n;p++){let e=0;
  while(n%p===0){n/=p;e^=1;}if(e)d*=p;}return d*n;}
function check(M,N,D){
  const A=2*(M-N)*(M+2*N)**2,B=2*(M+N)*(M-2*N)**2,C=M*(7*M*M-12*N*N);
  if(Math.min(A,B,C)<=0 || sf(M*M-N*N)!==D) throw Error("chart");
  const h=Math.max(A,B,C)/gcd(gcd(A,B),C);
  const a=BigInt(A),b=BigInt(B),c=BigInt(C);
  if(9n*(2n*a**3n+2n*b**3n+c**3n)!==(2n*a+2n*b+c)**3n)throw Error("J");
  return h;
}
let count=0,high=0;
for(let D=1;D<=5000;D++)if(sf(D)===D){
  let a=Math.floor(Math.sqrt(D));while(D%a)a--;
  let b=D/a, r=D===3?2:Math.floor(Math.sqrt(b/a));
  let M=a*r*r+b,N=b-a*r*r;
  const g=gcd(M,N);M/=g;N/=g;
  const h=check(M,N,D);
  if(128*h<b**3 || h>128*b**3)throw Error("height");
  high=Math.max(high,h/b**3);count++;
}
console.log(count,high);
```
The replay checks the positive primitive ratio and field for all 3,042 squarefree D≤5,000. It verifies the claimed upper construction, not the asymptotic.
