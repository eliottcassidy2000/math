# Erdős–Straus short multipliers: a continued-fraction meter and opposite prime banks

**Scope.** [Erdős #242](https://grandchallenge.ai/MATH-PROGRAMME/erdos/problems/0242/) asks whether 4/n is a sum of three positive unit fractions for every n≥2. This note does **not** solve that problem. It rules out two potential shortcuts for its Type II lane and gives an exact, factoring-free enumeration of the small-multiplier window. The bounded-window count and the existence of some solution in the full window remain different questions.

**Atlas starting points.** The [divisor symmetry card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/divisor-symmetry-unit-quotient/README.md) keeps the quotient after fixing a divisor relation. The [fixed-fiber ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) warns against replacing a fine window by an aggregate. The earlier [signed divisor prism](https://github.com/eliottcassidy2000/math/commit/d0cbf2b8e92bdb65b3e6237851d60d456618aeda) works at a fixed denominator x. Here fix the smaller scaled denominator Y instead. That produces a different exact arithmetic quotient.

## 1. Replace divisor search by one Euclidean algorithm

Fix an integer numerator m≥4, a prime p not dividing m, and an integer 1≤Y<p. Type II means
```
m/p = 1/x + 1/(pY) + 1/(pZ),    Y ≤ Z,    p does not divide x.
```
Write Y=ag and Z=bg with gcd(a,b)=1. Set D=mY−1. Multiplication gives
```
x(Db−a)=pabg.
```
The left factor Db−a is coprime to a and b: gcd(D,a)=1 because a divides Y, and gcd(a,b)=1. Since p does not divide x, p>Y≥a,g imply p divides Db−a. Hence Db≡a mod p and p does not divide b. Thus Db−a=pc with c dividing g. In particular a·c divides Y and gcd(a,c)=1 (any common prime would divide b since it does not divide D). Conversely each pair (a,c) satisfying
```
ac divides Y,    a,c > 0,    gcd(a,c)=1,    a+pc ≡ 0 mod D,
b=(pc+a)/D ≥ a
```
gives exactly one Type II solution by g=Y/a, x=bY/c and Z=bY/a. The forward and inverse are literal. This is [Jiang's short-window factorization, proof of Theorem 1.2](https://arxiv.org/html/2609.09204v1#S6), recorded here to specify which primitive ratio survives. It is not a new parametrization of the full equation.

Let r be the least nonnegative residue of −p mod D. For an admissible pair, r c − a = jD with j≥0 (a≤Y<D), and gcd(j,c)=1 since gcd(a,c)=1. Therefore
```
0 < r/D − j/c = a/(Dc) ≤ Y/(D c²) < 1/(2c²).
```
By [Legendre's continued-fraction criterion](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/khrushchev.pdf#page=48), j/c occurs among the lower convergents of r/D. If r=0 the list is empty. Conversely, scan the convergents, put a=r c−jD, and retain exactly the ones passing the displayed tests. This is O(log Y) candidates per Y from the Euclidean algorithm, without factoring Y or x². It does not improve the generic O(K log K) upper bound on the *number* of solutions with Y≤K.

## 2. Three exact prime banks

Let L_K = lcm{mY−1: 1≤Y≤K}. For primes in any of the following classes with p>mK², the inequality b≥a in the reconstruction is automatic. All three classes are invertible modulo L_K. Write S_p(K) for the number of solutions with Y≤K, counting each unordered pair (Y,Z) once.

| Class of p modulo L_K | S_p(K) |
|---|---:|
| 1 | 0 |
| −1 | K |
| −m | K + floor(K/m) |

- At p≡1, the condition is a+c≡0 mod D, impossible since 0<a+c≤2Y<D.
- At p≡−1, it is a≡c mod D, so a=c=1.
- At p≡−m, put mc−a=jD. The left side has absolute maximum in the positive direction D and is greater than −D. If j=0 then a=mc, hence c=1 and a=m, possible exactly when m divides Y. If j=1 then c=Y and a=1, always possible. These are distinct pairs.

Dirichlet supplies infinitely many primes for each fixed K. Thus for the original numerator m=4 the worst-case short-window count is at least K+floor(K/4) **unconditionally**. The small-prime data in [Jiang's Remark 6.3](https://arxiv.org/html/2609.09204v1#S6) suggest low ratios within the tested p range; they cannot imply a uniform o(K) pointwise bound over p. This construction does not contradict an average over p or a narrower range with p bounded as a function of K.

More subtly, for m=4 the zero bank can sit in the classical difficult residue p≡1 mod840: take the least prime p_K≡1 mod lcm(840,L_K). As K grows, the modulus is larger than 4K² (already the last two numbers 4K−1 and 4K−5 are coprime and their product exceeds 4K² for K≥2). Also log lcm(840,L_K)=O(K) by the elementary Chebyshev bound for lcm(1,…,4K). [Linnik's theorem](https://arxiv.org/abs/2303.06122) then gives log p_K=O(K). Therefore for infinitely many primes in that difficult residue there is **no Type II solution with Y≤c log p**, for some absolute c>0. This is a provable obstruction to a universally sufficient short search confined to that side of the window, not to a full Type II or Type I proof. The analogous progression p≡−4 gives explicit contrasting primes at exponential-in-K scale where there are at least 1.25K−1 short witnesses.

## 3. What remains

The Euclidean step is a two-mark ledger: Y fixes the modulus and the primitive ratio indexes a candidate cut. Forgetting Y or checking only a CRT wheel loses information about the actual prime. To turn this into a proof of #242 one would still need to force a successful continuation beyond the known avoidable window, or find a coupled Type I witness. Neither follows here. It also does not settle the pointwise Type I/II comparison for a complete prime fiber.

## Exact replay

The code compares the continued-fraction enumeration with direct denominator arithmetic in 26,282 windows, and separately checks the three prime-bank formulas. At K=4 the three example primes are 2311 (zero), 2309 (four), and 1151 (five).

```js
function gcd(x,y){while(y)[x,y]=[y,x%y];return x}
const mod=(x,m)=>((x%m)+m)%m,prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const check=(x,s)=>{if(!x)throw Error(s);};
function cf(r,d){let p0=0,p1=1,q0=1,q1=0, rr=r,dd=d,A=[];
 while(dd){let t=Math.floor(rr/dd);[rr,dd]=[dd,rr%dd];[p0,p1]=[p1,t*p1+p0];[q0,q1]=[q1,t*q1+q0];A.push([p1,q1]);}
 return A;
}
function fast(m,p,Y){
 const d=m*Y-1,r=mod(-p,d),out=[];
 for(const [j,c] of cf(r,d)){
  const a=r*c-d*j;if(a<=0||Y%(a*c)!==0)continue;
  const b=(p*c+a)/d;if(b<a)continue;
  const Z=b*Y/a, x=b*Y/c;
  check(Number.isInteger(b)&&p%x!==0&&x%p!==0&&m*x*Y*Z===p*Y*Z+x*(Y+Z),'inverse');
  out.push([x,Z]);
 }
 return out.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
}
function slow(m,p,Y){
 const A=[],d=m*Y-1;
 for(let x=Math.floor(p*Y/d)+1;x<=Math.floor(p*Y/(d-1));x++)if(x%p){
  const t=d*x-p*Y;if((x*Y)%t===0)A.push([x,x*Y/t]);
 }return A;
}
let checks=0;
for(let m=4;m<=8;m++)for(let p=m+1;p<800;p++)if(prime(p))for(let Y=1;Y<Math.min(p,41);Y++){
 check(JSON.stringify(fast(m,p,Y))===JSON.stringify(slow(m,p,Y)),'convergents');checks++;
}
const lcm=(x,y)=>x/gcd(x,y)*y,examples=[];
for(let K=2;K<=5;K++){
 let L=1;for(let Y=1;Y<=K;Y++)L=lcm(L,4*Y-1);
 for(const t of [1,-1,-4]){
  let p=Math.floor((4*K*K-t)/L+1)*L+t;while(!prime(p))p+=L;
  let count=0;for(let Y=1;Y<=K;Y++)count+=fast(4,p,Y).length;
  check(count===(t===1?0:t===-1?K:K+Math.floor(K/4)),'bank');
  if(K===4)examples.push({p,L,t,count});
 }
}
console.log({checks,examples});
```
