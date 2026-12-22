# Exact prime-power Gram norm: silver-ratio band and collective outlier threshold

For the variable-alphabet gcd Gram gate of [Kaczynski](https://github.com/eliottcassidy2000/math/blob/1888abe82ce94668e9638237b743306d5e104660/research/erdos25-variable-support-summable-alphabet-weighted-gram.md), breadth one permits an exact spectral solution, not merely a Schur bound. This is the sharp uniform Gram norm over *all finite aligned packets* of pure prime powers in a specified alphabet. Arbitrary residue compatibility only decreases this positive kernel. The fractional divisor-cover ratio may have a better independent bound; no claim that the Gram norm equals the cover optimum.

Let P be a nonempty prime alphabet with sum_(p in P)1/p<infty. Include all p^a, a>=1, and optionally modulus 1 (indicator eta=0 or 1). Define G_{uv}=gcd(u,v)/sqrt(uv). Its norm, equivalently the supremum of finite principal Gram norms, is as follows.

For p in P write r=p^(-1/2), T_p(a,b)=r^|a-b|, v_p(a)=r^a. Let
```
L0=max_p (1+r)/(1-r)
   =(sqrt(p_min)+1)/(sqrt(p_min)-1).
```
For lambda>L0 put A_p=(lambda-1)p+lambda+1 and
```
f_p(lambda) = [ 2p lambda/(A_p+sqrt(A_p²-4 lambda² p)) -1 ]/(p-1).
F(lambda) = eta/lambda + sum_p f_p(lambda).
```
If F(L0+)<=1, then ||G||=L0. Otherwise ||G|| is the unique lambda>L0 with F(lambda)=1. This is an exact scalar threshold (a collective isolated eigenvalue above the largest individual prime-power spectral band). At the lowest prime's own band edge f_{p_min}(L0)=1/(sqrt(p_min)+1).

## Proof

Cross-prime blocks are precisely v_p v_q^T. Hence G=D+v v^T, where D is block diagonal with blocks D_p=T_p-v_p v_p^T and optional zero at modulus 1, and v is the concatenation of v_p and optional scalar 1. The square norm of v is sum_p 1/(p-1)+eta<infty. Each D_p is positive invertible on the half-line, with tridiagonal inverse
```
D_p^(-1) = [(1+r²)I-r(S+S*)]/(1-r²),
```
where S is the unilateral shift. Direct matrix multiplication verifies the inverse including its first row (the subtractive r^(a+b) is exactly the boundary correction). The sine transform, or approximate constant vectors far from the boundary, gives ||D_p||=(1+r)/(1-r). Thus ||D||=L0.

For lambda>L0 the rank-one Schur test says G<=lambda I iff <v,(lambda-D)^(-1)v><=1. This scalar is F(lambda). To evaluate its p-block, D_p e1=(1-r²)(r^(a-1))_a, so v_p=r D_p e1/(1-r²). Write B=lambda D_p^(-1)-I with diagonal alpha=lambda(1+r²)/(1-r²)-1 and off-diagonal -beta=-lambda r/(1-r²). The Schur complement of its first coordinate gives the bounded half-line Green value g=<e1,B^(-1)e1>=2/(alpha+sqrt(alpha²-4beta²)); the smaller quadratic root is fixed by decay at infinity. Also (lambda-D_p)^(-1)=lambda^(-1)(I+B^(-1)). Use D_p²/(lambda-D_p)=lambda²/(lambda-D_p)-lambda-D_p and D_p(1,1)=1-r². The block contribution is r²/(1-r²)² [lambda g-(1-r²)], simplifying to f_p above. It is positive and strictly decreasing, with limit zero as lambda tends to infinity. Summability and the finite gap to the second-prime band permit taking the right limit at L0. The Schur test proves the threshold dichotomy.

If the variable alphabet has divergent prime reciprocal mass, the uniform Gram norm is already infinite at breadth one: the aligned rows p (just the first power per prime) have matrix diag(1-1/p)+v v^T, whose rank-one norm grows as sum 1/p. This shows precisely why some alphabet summability is necessary for a norm estimate over every possible packet, not for every possible cover theorem.

## Exact band-to-outlier transition for initial prime alphabets

For p_min=2 the band L0=3+2 sqrt(2)=(1+sqrt(2))². For the first n primes, without modulus 1 the norm remains exactly that silver-ratio square through n=146268; the first collective outlier appears at n=146269 (last prime 1961173). With modulus 1 it appears much sooner, at n=101 (last prime 547). Both thresholds are rigorously bracketed below by integer interval arithmetic, not an unguarded floating scan.

The two adjacent values of F(L0) are respectively
```
eta=0: 0.9999999866658774583... ; 1.0000000922694693857...
eta=1: 0.9998971601254011133... ; 1.0002766504133831482...
```
The crossing reflects a collective summation of reciprocal-size prime weights, rather than any single prime acquiring a deeper exponent. It explains why a finite-alphabet product bound overprices many sparse one-tower packets even though their own individual ladders retain the same band.

## Exact interval replay

Use Q=10^30 and rational lower/upper bounds on L0 from integer square root. For p>=3, f_p(lambda) is decreasing in lambda and in the square-root term in its denominator. Substitute the appropriate endpoint and integer floor/ceiling of the radical to get rigorous bounds scaled by Q. At p=2 evaluate sqrt2-1 directly. Summing intervals then gives certificates at the first crossing; monotonicity in alphabet size excludes every smaller initial prefix.

```js
const Q=10n**30n;
function sqrt(n){if(n<0n)throw Error("negative");if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}
const u=sqrt(2n*Q*Q),Llo=3n*Q+2n*u,Lhi=Llo+2n;
function bounds(p){
 if(p===2n)return [u-Q,u-Q+1n];
 function f(l,up){let a=(l-Q)*p+l+Q,d=a*a-4n*l*l*p,s=sqrt(d)+(up?0n:1n),den=(p-1n)*(a+s),num=Q*(2n*p*l-a-s);return up?(num+den-1n)/den:num/den}
 return [f(Lhi,false),f(Llo,true)]
}
let cap=1961173,sieve=new Uint8Array(cap+1),lo=0n,hi=0n,c=0;
let oLo=Q*Q/Lhi,oHi=(Q*Q+Llo-1n)/Llo,rows=[];
for(let j=2;j<=cap;j++)if(!sieve[j]){
 c++;if(j*j<=cap)for(let k=j*j;k<=cap;k+=j)sieve[k]=1;
 let [a,b]=bounds(BigInt(j)),beforeHi=hi;lo+=a;hi+=b;
 if(j===547){if(c!==101||beforeHi+oHi>=Q||lo+oLo<=Q)throw Error("unit threshold");rows.push([j,c]);}
 if(j===1961173){if(c!==146269||beforeHi>=Q||lo<=Q)throw Error("nonunit threshold");rows.push([j,c]);}
}
if(rows.length!==2)throw Error("prime census");
```

## Three historical lenses

- [March S11b tridiagonal transitive-tournament spectrum](https://github.com/eliottcassidy2000/math/blob/12ff3aac5ab45ed05f8948575a9f0e2242a8971b/04-computation/transitive_eigenvalue_formula.py) uses a finite Jacobi transfer and its limiting band. Here an exact half-line Dirichlet inverse and a separate rank-one scalar decide if a new eigenvalue exceeds the band.
- [March S25h blue-line bipartite skeleton](https://github.com/eliottcassidy2000/math/blob/f8deb48d22d6b9480a25441da36760c4fe4a0fb1/03-artifacts/drafts/bipartite-skeleton-synthesis-S25h.md) exhibits the silver ratio eigenvalues. Here the *square* of that ratio is the dyadic Gram band edge, from a distinct explicit kernel; the shared constant has no asserted graph isomorphism.
- [October THM-4630 Hofstadter Q silver-ratio jitter model](https://github.com/eliottcassidy2000/math/blob/cef0e4e3a96f84821663cbf04016f3ebcac14028/01-canon/theorems/THM-4630-hofstadter-q-jitter-is-the-silver-ratio-arma-fixed-point-rho1-equals-1-minus-sqrt2.md) distinguishes a recurrence model's closed-form correlation from its empirical source. Here the geometric covariance and Jacobi inverse are exact, and the collective outlier is certified by deterministic interval arithmetic, not a time-series fit.

This is a sharp Gram estimate in the one-prime-per-row subclass; it neither solves the multi-tower cover optimum nor proves unrestricted Erdős #25.
