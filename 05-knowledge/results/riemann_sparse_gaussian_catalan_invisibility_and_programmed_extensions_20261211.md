# Catalan-sized Gaussian obstructions invisible at every integer parameter
2026-12-11 · riemann

The [cubic hidden-parameter example](https://github.com/eliottcassidy2000/math/commit/044e0246f721e5782cf2d6981c0909206c508872) extends to every odd prime clock order m. It yields two complementary results: a **complete** hidden quotient of size exp((log 2+o(1)) times the deletion rank), and independently an exact way to prescribe arbitrarily large residue degrees and depths at many characteristics in one bank.

## Exact global quotient at prime clock order

Let m be an odd prime, L≥m+1, gcd(m,L)=1, and use target rank r=mL with first-read depths {1,m²}. Divide the two Gaussian binomials by their monic polynomial gcd G. The resulting quotient is exactly
```
Z[q]/(residual reads)  ≅  Z[ζ_m] / ( binom(L,m)/L ).
```

Indeed the first Gaussian row has precisely the factors Φ_d for d>1 dividing mL. Among these, the missing factors in the depth-m² row are precisely those with d dividing m², by the usual cyclotomic carry test. Only d=m qualifies, so the first residual is Φ_m. At ζ_m the unnormalized second row is binom(L,m): apply the Gaussian binomial product and group the factors into L blocks of m, each contributing 1+t^m; the coefficient at t^(m²) has no twisting sign because m is odd.

The ideal of G(ζ_m) is (L). For each prime p≠m, the only factors in G that can vanish mod p at a primitive m-th root have indices m p^j, 1≤j≤v_p(L). Their values are p times local units: use Φ_(mp^j)(X)=Φ_m(X^(p^j))/Φ_m(X^(p^(j−1))) and differentiate numerator and denominator at ζ_m, where the relevant derivatives of Φ_m are units. At p=m none of the surviving divisor indices are m-powers, since gcd(m,L)=1 and m itself was removed. These local valuations give (L) as an ideal. Dividing yields the asserted residual quotient.

Take L=2m−1. The integer in the quotient is the Catalan number C_(m−1)=binom(2m−2,m−1)/m. Its prime factors are all ≤2m−2; m cancels exactly, and the only candidate p≡1 mod m in that range is the composite m+1. Hence **every integer q** yields the unit ideal for the normalized reads: no supported residue field F_p contains a primitive m-th root. This applies to the whole quotient, not just a selected p-primary summand. Its cardinality is C_(m−1)^(m−1); Stirling gives log cardinality = (log 2+o(1))r. The first two examples are rank 15 with quotient Z[ζ₃]/(2), of size 4, and rank 45 with quotient Z[ζ₅]/(14), of size 38,416.

## Programming many residue registers in one bank

For any finite menu of pairs (f_i,a_i) of positive integers, choose an odd prime m≡1 modulo the least common multiple of the f_i, and distinct primes p_i>m of order f_i mod m. These choices exist by the cyclicity of F_m^× and [Dirichlet's theorem on primes in arithmetic progressions](https://ocw.mit.edu/courses/18-785-number-theory-i-fall-2021/mit18_785f21_lec18.pdf). Choose L≥m+1 by CRT with
```
L ≡ 2 mod m,
L ≡ 1 + m p_i^a_i mod p_i^(a_i+1)    for every i.
```
At p_i the exact residual obstruction has depth a_i and splits into (m−1)/f_i copies of the integer ring of the unramified degree-f_i extension modulo p_i^a_i.

To verify the depths directly, a nonunit residual factor at the root in characteristic p_i must have index d=m p_i^j. Since d>m², the carry condition is 1≤L mod p_i^j < m; remainder zero would have been removed by G. The congruence makes this true exactly for j≤a_i. Each factor adds one digit at every place above p_i. The primitive m-th roots over F_p_i have exact degree f_i (Frobenius raises them to p_i), proving the description and minimal read. A register whose residue degree is not divisible by f_i sees nothing there, even if ramified or of arbitrary precision. The unramified degree-f_i register reads all a_i digits at its Teichmüller root. Other characteristics outside the menu are not controlled by this CRT construction; the Catalan construction above is the separate wholly invisible family.

For example m=7, characteristics 13,11,17 give residue degrees 2,3,6. For respective depths 1,2,3 the CRT rank in the replay is 77,088,286,282. As in the marked Hodge/Frobenius examples, precision at a fixed residue register is not a substitute for changing which Frobenius orbit a probe can see. No global shtuka interpretation is required for this finite polynomial statement.

## Exact replay

Checks 68 complete cyclotomic norm calculations and three CRT depth/degree assignments. The norm checks use polynomial division and integer Bareiss determinants, not floating-point evaluations of roots of unity.

```js
const cpoly=new Map();
function phi(n){
 if(cpoly.has(n))return cpoly.get(n);
 let a=Array(n+1).fill(0n);a[0]=-1n;a[n]=1n;
 for(let d=1;d<n;d++)if(n%d===0){
  const b=phi(d),r=Array(a.length-b.length+1).fill(0n);
  for(let i=a.length-1;i>=b.length-1;i--){
   const j=i-b.length+1,x=a[i];r[j]=x;
   if(x)for(let k=0;k<b.length;k++)a[j+k]-=x*b[k];
  }
  if(a.some(x=>x))throw Error("polynomial division");
  a=r;
 }
 cpoly.set(n,a);return a;
}
function mul(a,b){
 const c=Array(a.length).fill(0n);
 for(let i=0;i<c.length;i++)for(let j=0;j<c.length;j++)c[(i+j)%c.length]+=a[i]*b[j];
 return c.map(x=>x-c.at(-1));
}
function evaluate(f,m){
 const a=Array(m).fill(0n);for(let i=0;i<f.length;i++)a[i%m]+=f[i];
 return a.map(x=>x-a.at(-1));
}
function norm(a){
 const m=a.length,b=Array.from({length:m-1},(_,i)=>Array.from({length:m-1},(_,j)=>a[(i-j+m)%m]-a[(m-1-j+m)%m]));
 let z=1n,sign=1n;
 for(let i=0;i<b.length-1;i++){
  let q=i;while(q<b.length&&b[q][i]===0n)q++;
  if(q===b.length)return 0n;
  if(q!==i){[b[q],b[i]]=[b[i],b[q]];sign=-sign;}
  const t=b[i][i];for(let j=i+1;j<b.length;j++)for(let k=i+1;k<b.length;k++){
   const u=b[j][k]*t-b[j][i]*b[i][k];if(u%z)throw Error("Bareiss");b[j][k]=u/z;
  }
  z=t;
 }
 return sign*b.at(-1).at(-1);
}
function choose(n,k){let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n+1-j)/BigInt(j);return x;}
const abs=x=>x<0n?-x:x;
let checks=0;
for(const m of [3,5,7,11,13,17,19])for(let L=m+1;L<=2*m-1;L++){
 const r=m*L, k=m*m,first=[],second=[],common=[];
 for(let d=2;d<=r;d++){
  const a=r%d===0,b=k%d>r%d;
  if(a&&b)common.push(d);else if(a)first.push(d);else if(b)second.push(d);
 }
 if(first.join()!==String(m))throw Error("first residual");
 const evaluateProduct=t=>t.map(d=>evaluate(phi(d),m)).reduce(mul,Array.from({length:m},(_,j)=>j===0?1n:0n));
 const B=choose(L,m)/BigInt(L);
 if(abs(norm(evaluateProduct(common)))!==BigInt(L)**BigInt(m-1)||abs(norm(evaluateProduct(second)))!==B**BigInt(m-1))throw Error("cyclotomic norm");
 let q=B;for(let i=2n;i<=q;i++)if(q%i===0n){
  if(i===BigInt(m)||i%BigInt(m)===1n)throw Error("integer-visible");
  while(q%i===0n)q/=i;
 }
 if(L===2*m-1&&B!==choose(2*m-2,m-1)/BigInt(m))throw Error("Catalan");
 checks++;
}
const m=7n,targets=[[13n,1n,2],[11n,2n,3],[17n,3n,6]],mod=(a,b)=>(a%b+b)%b;
let L=2n,D=m;
for(const [p,a] of targets){
 const s=p**(a+1n),t=1n+m*p**a;
 while(mod(L-t,s))L+=D;D*=s;
}
while(L<8n)L+=D;
for(const [p,a,d] of targets){
 let t=p%m,f=1;while(t!==1n){t=t*p%m;f++;}
 if(f!==d)throw Error("extension degree");
 let q=p,k=0n;
 for(;q<=L*p;q*=p){if(1n<=L%q&&L%q<m)k++;}
 if(k!==a)throw Error("CRT depth");checks++;
}
console.log({checks,L:String(L),rank:String(m*L)});
```
