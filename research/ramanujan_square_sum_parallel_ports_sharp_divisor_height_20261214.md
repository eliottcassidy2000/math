# Sharp logarithmic height of parallel square-sum ports

Let H_n(m) be the least possible maximum label in an induced square-sum realization of the one-subdivision of the complete loopless multigraph on n named hubs, with m distinct parallel edges for every pair. Adjacency in the integer host means that the sum of two distinct positive labels is a square. Equivalently a single bank at this height realizes every loopless multigraph on these n hubs of maximum multiplicity m, by deleting unused ports.

**Theorem.** For every fixed n≥2, as m tends to infinity, with natural logarithms,
```
log H_n(m) = (1/log 2 + o(1)) log m · log log m .
```
Thus there is no polynomial-in-m height bound, even for only two hubs. The theorem extends the [fixed-multiplicity quadratic construction](https://github.com/eliottcassidy2000/math/blob/d8ec75a306c3d339c32b564fc8e6c983dd893834/research/square_sum_subdivision_quadratic_mixed_guards_erdos_20261214.md) in a different regime; it does not improve that n² bound for fixed m.

## Lower bound: every port reads the same integer through a factor pair
Let A<B be any two hub labels. A common neighbor X has A+X=y² and B+X=z², hence B−A=(z−y)(z+y). The unordered factor pair determines y,z and X. In particular m≤d(B−A), where d is the divisor-count function. For completeness the upper half of the classical maximal-order estimate follows by splitting the prime factors of D at Y=log D/(log log D)³. The log divisor contribution of primes ≤Y is at most Y log(1+log D/log 2)=o(log D/log log D). For larger primes p, log(e+1)≤e log 2 and Σe≤log D/log Y, so
```
log d(D) ≤ (log 2 + o(1)) log D / log log D .
```
Use D≤H_n(m), monotonicity of x/log x for large x, and H_n(m)≥m to get the claimed lower asymptotic. The standard divisor-maximal-order context is [Buttkewitz, Elsholtz, Ford and Schlage-Puchta](https://www.ford126.web.illinois.edu/wwwpapers/ddn.pdf).

## Upper bound: one guard prime per named pair
Choose distinct odd guard primes q_e, one for each pair e={i,j}. Fix a quadratic nonresidue r_e modulo q_e. Let T=8∏q_e². Let M be a product of k distinct odd primes disjoint from the guards, to be specified below. For each hub h, choose b_h in [hT,(h+1)T), with b_h≡0 mod 8, by CRT. At modulus q_e² set b_h≡0 if h is an endpoint of e and b_h≡r_e M⁻¹ otherwise. Choose L=(1+(n+1)T)², so L≡1 mod every guard square. Set A_h=M L b_h+5. These labels are strictly increasing and all 5 mod 8.

For e={i,j}, i<j, write A_j−A_i=4q_e² c_e M. Then c_e is a positive even integer, c_e≥2L, because b_j−b_i is a positive multiple of 8q_e². It is also bounded above in terms of n and the guard primes alone. For any divisor v of M with v≤√M, put u=c_e M/v and take
```
B_e(v)=q_e²(u−v)²−A_i.
```
The two prescribed roots are q_e(u−v) and q_e(u+v). Both are odd since u is even and v odd. The port is positive: the smaller root is at least q_e(2L−1)√M, whose square exceeds A_i≤LnTM+5 by the choice of L.

This certifies the full induced graph:
- Hubs are 5 mod 8, so any two sum to 2 mod 8. Ports are 4 mod 8, since their smaller root is odd, so any two sum to 8 mod 16. Neither sum can be a square. The two families are disjoint.
- Each intended hub contacts its port by the displayed roots. Modulo q_e the port is −5 while every other hub is 5+r_e. Their sum is a nonresidue, so no other hub contacts it.
- For a fixed edge, u−v=c_e M/v−v is strictly decreasing in v, and positive, so all ports are distinct. Ports for different pairs cannot coincide: their exact two-hub neighborhoods are different.

The guard prime makes the incidence literal even though all pairs reuse the same pool of divisors. Compare the [named square-sum incidence](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/square-sum-availability-graceful-use-tiling-fibers.md) and the [divisor-symmetry quotient](https://github.com/eliottcassidy2000/abstract-structures/blob/df16e354ad5a544700f49a059df488c3d820f248/concepts/divisor-symmetry-unit-quotient/README.md). This is analogous to the [short Erdős–Straus CRT banks](https://github.com/eliottcassidy2000/each-problem/blob/d8239f57f0f6e857152efc75a0a60d48b1b4bf89/erdos-242/short-type-ii-rational-bank-square-divisor-rays.md) in separating an exact factor read from its residue guard; it gives no Egyptian-fraction witness.

## Balanced divisors give the sharp scale
Take the first k=ceil(log₂(4m)) available odd primes outside the guard set, let P be their maximum, and put Δ=ceil(√k) log P. The log of a uniformly chosen divisor of M is the sum of independent fair 0/log p choices. Its mean is half log M and its variance is at most k(log P)²/4. Chebyshev puts at least 3/4 of the divisors within Δ of the midpoint. Complementation v↔M/v gives at least (3/8)·2^k choices in the lower half, so there are at least m usable v with
```
√M · exp(−Δ) ≤ v ≤ √M.
```
The construction has height at most C_n M exp(2Δ), with C_n independent of m: u≤c_e√M exp(Δ). Standard [nth-prime estimates](https://doi.org/10.1215/ijm/1255631807) give log M=(1+o(1))k log k for fixed n, and Δ=O(√k log k). Together with k=(log m)/log 2+O(1), this proves the upper asymptotic. Only the elementary nth-prime scale is used, not RH or a prime in a specified CRT progression. More generally if the guards are the first binom(n,2) odd primes, the same explicit formulas give
```
log H_n(m) = O(n² log(n+2) + log(m+2) · log(n+log(m+2))).
```
This joint bound is an available construction, not asserted sharp when n grows.

## Exact replay
This checks 78,772 pair sums with integer square roots. At m=29 the tested hub/port counts for n=2,3,4,5 are 31,90,178,295.

```js
function primes(n){
 const P=[];for(let p=3;P.length<n;p+=2)if(P.every(q=>q*q>p||p%q))P.push(p);return P.map(BigInt);
}
function mod(x,m){const r=x%m;return r<0n?r+m:r;}
function inv(x,m){
 let a=mod(x,m),b=m,s=1n,t=0n;
 while(b){const q=a/b;[a,b]=[b,a-q*b];[s,t]=[t,s-q*t];}
 if(a!==1n)throw Error("inverse");return mod(s,m);
}
function isqrt(n){
 if(n<2n)return n;let a=1n<<BigInt((n.toString(2).length+1)>>1);
 for(;;){const b=(a+n/a)>>1n;if(b>=a)return a;a=b;}
}
function power(a,k,p){let r=1n;for(;k;k>>=1n,a=a*a%p)if(k&1n)r=r*a%p;return r;}
function make(n,m){
 const e=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)e.push([i,j]);
 const k=Math.ceil(Math.log2(4*m)),P=primes(e.length+k),Q=P.slice(0,e.length),R=P.slice(e.length);
 let div=[1n],M=1n;for(const p of R){div.push(...div.map(x=>x*p));M*=p;}
 const W=R[R.length-1]**BigInt(2*Math.ceil(Math.sqrt(k)));
 const F=div.filter(r=>r*r<=M&&r*r*W>=M).slice(0,m);if(F.length!==m)throw Error("balanced divisor count");
 const T=Q.reduce((w,p)=>w*p*p,8n),L=(1n+BigInt(n+1)*T)**2n;
 const nr=Q.map(p=>{let a=1n;while(power(a,(p-1n)/2n,p)===1n)a++;return a;});
 const hub=Array.from({length:n},(_,h)=>{
  let b=0n,S=8n;for(let l=0;l<e.length;l++){
   const [i,j]=e[l],p=Q[l]*Q[l];
   const c=h===i||h===j?0n:mod(nr[l]*inv(M,p),p);
   b+=S*mod((c-b)*inv(S,p),p);S*=p;
  }
  return M*L*(b+BigInt(h)*T)+5n;
 });
 const vertices=hub.map(x=>[x,-1,-1]);
 e.forEach(([i,j],l)=>{
  const q=Q[l],d=(hub[j]-hub[i])/(4n*q*q);
  for(const r of F){
   const s=d/r,y=q*(s-r);if(y<=0n||y*y-hub[i]<=0n||d%r!==0n)throw Error("port formula");
   vertices.push([y*y-hub[i],i,j]);
  }
 });
 return vertices;
}
let checks=0,fixtures=[];
for(const n of [2,3,4,5])for(const m of [1,2,3,5,12,29]){
 const A=make(n,m);if(A.length!==n+m*n*(n-1)/2||new Set(A.map(x=>x[0])).size!==A.length)throw Error("inventory");
 for(let j=0;j<A.length;j++)for(let i=0;i<j;i++){
   const c=A[i][0]+A[j][0],z=isqrt(c),want=i===A[j][1]||i===A[j][2];if((z*z===c)!==want)throw Error("not induced");
   checks++;
 }
 if(m===29)fixtures.push([n,A.length,A.reduce((a,b)=>a>b[0]?a:b[0],0n).toString().length]);
}
console.log({checks,fixtures});
```
