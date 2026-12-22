# Reciprocal powerful faces: the negative quadratic phase moves the first anchor from (T-1)P to P

2026-12-22. Extends [Neményi's finite-height phase staircase](https://github.com/eliottcassidy2000/math/blob/09d4d177857d124cee6e05b742ec14a1b6c3aedc/research/nemenyi-erdos-reciprocal-face-finite-transfer-phase-staircase.md). The original chart has b_i=1 mod T and first full positive anchor (T-1)P. We construct a different chart with the same modulus sizes, gcd one, and b_i=-1 mod T. The physical phase, not the Haar exponent, changes.

## 1. Negative square phase with disjoint supports
Fix n>=4, m=n-1. Choose a fixed prime q>n with q=1 mod4 and T=q^(2k), k>=1. Choose M the product of primes <=n. A root r0 of -1 mod q lifts uniquely along its Hensel branch to r0²=-1 mod T. CRT gives 0<r<MT with r²=-1 mod T and r=1 mod M. Define
```
b_i=(r+iMT)^2, i=1,...,m; P=product b_i;
offsets 0 and x_i=P/b_i; X=max x_i.
```
Each b_i is coprime to T. Any shared prime of the roots divides (j-i)MT, hence divides M or T, impossible. Thus the b_i are pairwise coprime and gcd of the offsets is one. Their sizes are Theta_n(T²); P=Theta_n(T^(2m)), X=Theta_n(T^(2m-2)). All b_i=-1 mod T, so P=(-1)^m mod T and x_i=(-1)^(m-1) mod T. The extra face has anchor z=(-1)^m mod T.

At z=P the m ordinary packets are all active, and so is the extra T packet. No positive z<P can activate all ordinary packets. Thus P is the earliest full anchor, optimal within this physical whole-packet construction.

## 2. Exact finite marked mean
Let W(z)=product of p^(v_p(z)/2) over exponents >=2, all arguments positive. Since all packets are coprime squares, the actual product W(z) product_i W(z+x_i) is bounded below by
```
F(z)=(1+(T^(m/2)-1) 1[z=(-1)^m mod T])
     product_i (1+(b_i^(m/2)-1)1[b_i|z]).
```
For a subset S of j packets let D=product_{i in S} b_i and C=product_{i in S}(b_i^(m/2)-1). The ordinary count is floor(Y/D). Since D=(-1)^j mod T, the count also carrying the extra T packet is
```
a_j = 1 if j=m mod2, T-1 otherwise,
N_ST(Y)= floor((floor(Y/D)+T-a_j)/T).
```
It is exact for all integer Y>=0. The marked mean is the sum over S of C times the ordinary count plus C(T^(m/2)-1) times N_ST, divided by Y. Half the subset levels have a first-anchor advance by T-1, half retain its delay. At the full level the sign is always favorable.

For noninteger alpha with Y=floor(T^alpha), the exponent of the marked mean is the maximum of the following surviving terms:
- ordinary j, alpha>2j: j(m-2);
- extra j, alpha>2j+1: (j+1/2)(m-2);
- extra favorable parity j, 2j<alpha<2j+1: m(j+1/2)-alpha.
Terms with no occurrences do not enter; j=0 ordinary always gives the baseline 1. All implied constants depend only on fixed n. This is an exact parity-alternating finite staircase with early-anchor spikes, not a uniform Haar transfer.

At the optimal first full anchor Y=P, the one summand F(P)=T^(m/2) P^(m/2) gives
```
(1/P) sum_{1<=z<=P} actual products >= T^(m/2) P^((m-2)/2)
 = Theta(X^((2m²-3m)/(4m-4))).
```
Here Theta applies to the displayed lower bound, not the unknown actual mean. In the interval 2m<alpha<2m+1 the exact marked exponent is m²+m/2-alpha. In particular at n=5 (m=4), Y=P=Theta(X^(4/3)), the marked lower mean is Theta(X^(5/3)), larger than the limiting Haar exponent 3/2 by 1/6 in the offset scale. This is a genuine early finite mean spike concentrated at a known single integer, and cannot be confused with an improved maximum of the limiting Haar moments or a uniform Erdős #367 bound.

## 3. Archive mechanisms
- [Antiperiodic Christoffel quadratic signs](https://github.com/eliottcassidy2000/math/commit/3621f1f1c7f93123f624424098b023804839d28c) distinguishes a physically realizable negative sign from a formal independent sign. Here q=1 mod4 supplies a negative *square* in every power and Hensel preserves the sign.
- [Signed dihedral Brier phase orbits](https://github.com/eliottcassidy2000/math/commit/9dc1d36440f667a7e5182d2b6a2812ea84fde625) shows how a sign change can alter the least representative without changing the covered clock. Here the two charts have identical packet scale and opposite physical delay.
- [Shared-phase anchor inversion](https://github.com/eliottcassidy2000/math/commit/fbc541a41af1f4181b9971bb720b3dee74b28452) keeps exact anchor incidence in an inclusion-exclusion expansion; here the inverse of D gives the parity-dependent next hit.

The [Principia read-only Collatz research notes](https://github.com/PrincipiaMathOrg/collatz/blob/main/RESEARCH_NOTES.md) make a related distinction between an arbitrary finite congruence word and its actual integer representative. In both settings phase information is necessary for finite-height realization; this construction supplies an explicit phase change for the reciprocal faces only, not a Collatz certificate.

## 4. Exact replay
18 integer configurations at n=4,...,9 and even q-depths 2,4,6, with 7,560 subset threshold-count checks. Run as a JavaScript function body:
```js
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};const mod=(a,m)=>((a%m)+m)%m;function pow(a,n){let r=1n;while(n){if(n&1n)r*=a;a*=a;n>>=1n}return r}function prime(x){if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true}
let cases=0,subsetChecks=0,fixture=null,brute=0;
for(let n=4;n<=9;n++){
 let m=n-1,q=n+1;while(q%4!==1||!prime(q))q++;
 let Q=BigInt(q),M=1n;for(let i=2;i<=n;i++)if(prime(i))M*=BigInt(i);
 let root=0n;for(let a=1n;a<Q;a++)if((a*a+1n)%Q===0n){root=a;break}
 for(let e=1,U=Q;e<=6;e++){
  if(e>1){let found=false;for(let k=0n;k<Q;k++)if((pow(root+k*U,2n)+1n)%(U*Q)===0n){root+=k*U;found=true;break}if(!found)throw Error("lift");U*=Q;}
  if(e%2)continue;let T=U,r=root;while(r%M!==1n)r+=T;
  let v=Array.from({length:m},(_,i)=>r+BigInt(i+1)*M*T),b=v.map(x=>x*x),P=b.reduce((a,x)=>a*x,1n),xs=[0n,...b.map(x=>P/x)];
  if(xs.reduce(gcd)!==1n||b.some(x=>x%T!==T-1n))throw Error("prim");
  for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)if(gcd(b[i],b[j])!==1n)throw Error("pair");
  for(let y of xs.slice(1))if((P+y)%T!==0n)throw Error("extra");
  for(let mask=0;mask<(1<<m);mask++){
   let D=1n,C=1n,j=0;for(let i=0;i<m;i++)if(mask>>i&1){D*=b[i];C*=pow(v[i],BigInt(m))-1n;j++}
   let a=(m-j)%2===0?1n:T-1n,anchor=a*D;
   if(mod(anchor-((m%2===0)?1n:-1n),T)!==0n)throw Error("phase");
   for(let Y of [0n,anchor-1n,anchor,anchor+D*T-1n,anchor+D*T]){let k=Y/D,got=(k+T-a)/T;if(got!==(Y<anchor?0n:1n+(Y-anchor)/(D*T)))throw Error("count");subsetChecks++}
  }
  if(n===5&&e===2)fixture={q,T:String(T),r:String(r),M:String(M),b:b.map(String),P:String(P),X:String(xs.reduce((a,b)=>a>b?a:b))};
  cases++;
 }
}
return {cases,subsetChecks,fixture};
```
