# Norm budgets for active CRT coordinates in antipodal digit cubes

This sharpens the [support-packing theorem](https://github.com/eliottcassidy2000/math/commit/48d4c52564f77357f9802ffb793ce79ac20d938a) and complements the independent sixteen-dimensional norm audits. It gives dimension-dependent bounds on how many primary clocks can vary, and a converse existence test at broad Fermat views.

Let k be a power of two, B>=4, m=B^k+1. A common-lift polynomial phase on the m-grid has independently selectable primary images; their varying digit supports are disjoint. If p_i^a_i is an active primary factor, write Q_i=m/p_i^a_i. Pick two distinct primary outputs. Their difference is represented by a nonzero signed polynomial P_i of degree<k, supported on that primary's private digit coordinates, with Q_i dividing P_i(B).

**Integral cofactor budget.** The full integer Q_i (not just its radical) divides N(P_i)=|Res(Z^k+1,P_i)|. Evaluation at B gives a left null functional modulo Q_i on the multiplication matrix on Z[Z]/(Z^k+1); its first coordinate is one, so complete it to an invertible row change modulo Q_i. Then the determinant vanishes modulo Q_i. If w_i is support weight, orthogonality across all k roots of Z^k+1 gives sum |P_i(zeta)|²=k w_i. AM-GM gives N(P_i)<=w_i^(k/2). Since supports are disjoint,
```
sum_(active i) ceil(Q_i^(2/k)) <= k.
```
This is an all-factor necessary bound on the actual geometric support budget. In particular if there are r>=2 active primaries, multiplying Q_i gives >=m^(r-1), so AM-GM gives
```
k >= r m^(2(r-1)/(kr)) > r B^(2(r-1)/r).
```
Consequences: B>=k/2 permits at most one active prime at ANY factorization. More generally r independent primary clocks require B<(k/r)^(r/(2(r-1))). This uses the full cofactor rather than the smallest visible collision prime. It explains why the named support seam can survive exact local visibility but cannot be spent arbitrarily many times.

**Converse support budget.** If 2^s>Q_i and s<=k, select any s named digit positions. Two of their 2^s binary words agree modulo Q_i and their difference is nonzero modulo m (its magnitude is <m). Thus a two-valued phase on that primary exists. Allocate disjoint such position banks to construct multiple primary clocks. More finely, if sum_(j=0)^t binom(s,j)>Q_i, restrict to words of weight<=t and the recovered signed vector has weight<=2t. This is constructive support existence rather than a lower bound from a single collision.

For B=4 the one-primary sufficient condition is p_i^a_i>=2^k+1, since m=4^k+1 and cofactor<2^k. In particular every completely factored composite Fermat modulus F5,...,F11 has a nonconstant base-four common-lift phase in its largest prime sector: k=2^(j-1); the product of the other factors has respective bit lengths 10,19,56,51,184,190,177, all below k=16,32,64,128,256,512,1024. These products and their divisibility were checked as exact BigInts using the [published factor ledger](https://www.fermatsearch.org/factors/composite.php). Thus sufficiently rich digit dimensions can create a phase even at known composite moduli. This is not a criterion that rules out additional Fermat primes.

## Independent 16-coordinate norm audit

As an independent check of Riemann and Euclid's classification, enumerate signed words modulo negacyclic rotation alone. There are 1,345,211 orbits including zero; 47,929 distinct nonzero norms, maximum 2,311,094,272. There are 23,303 norm prime divisors, including 23,194 congruent to 1 mod32. Squaring 2 modulo those primes gives the following complete eligible prime/rung list:
```
rung     prime(s)
3        257
5        641, 6700417
6        274177
11       319489, 974849
12       114689
18       13631489
```
At k=16, B>=4, rung3 is ineligible. All further prime-only collision possibilities are confined to the named finite rungs. This independently agrees with their composite escape classification. For F6 base16 I also independently found 160 signed nonzero differences divisible by 274177 with support histogram 7:32, 8:32, 10:64, 12:32. The 160 maximal four-point binary fibers split into two affine classes, neither a parallelogram. These reproduce peer results, not a new determination of the least F6 polynomial degree.

Reproducible norm calculation (only integer arithmetic). For a length-2h signed vector split P(X)=A(X²)+XB(X²). Relative norm is A(Y)²-YB(Y)² modulo Y^h+1; iterate to length one. In the recursion each coefficient is a normalized Fourier average of a product of distinct original conjugate values. Parseval bounds every intermediate value at depth 3 by (256/8)^4=1048576, so all coefficient products and sums are exact using ordinary integers below 2^53. Factoring norms by trial primes through sqrt(max) followed by modular repeated squaring gives the table. The all-zero vector alone has zero norm by cyclotomic irreducibility.
```js
const k=16,N=3**k,P=3**(k-1);
function norm(a){
 let n=a.length;if(n===1)return Math.abs(a[0]);let h=n>>1,b=Array(h).fill(0);
 for(let i=0;i<h;i++)for(let j=0;j<h;j++){
   let z=i+j;b[z%h]+=(z<h?1:-1)*a[2*i]*a[2*j];
   z=i+j+1;b[z%h]-=(z<h?1:-1)*a[2*i+1]*a[2*j+1];
 }return norm(b);
}
let Z=new Set,rep=0,max=0;
for(let x=0;x<N;x++){
 let v=x,j=0;for(j=1;j<2*k;j++){v=(3*v%N)+2-Math.floor(v/P);if(v<x)break;if(v===x){j=2*k;break}}
 if(j!==2*k)continue;rep++;let a=[],z=x;for(let i=0;i<k;i++){a.push(z%3-1);z=Math.floor(z/3)}
 let d=norm(a);max=Math.max(max,d);Z.add(d);
}
if(rep!==1345211||Z.size!==47930||max!==2311094272)throw Error("norms");
let primes=[];for(let i=2;i*i<=max;i++){let p=true;for(let d of primes){if(d*d>i)break;if(i%d===0){p=false;break}}if(p)primes.push(i)}
let all=new Set;for(let n of Z){let z=n;if(z<=1)continue;for(let p of primes){if(p*p>z)break;if(z%p===0){all.add(p);while(z%p===0)z/=p}}if(z>1)all.add(z)}
let C=[];for(let p of all){if(p%32!==1)continue;let v=2n%BigInt(p);for(let j=0;j<=32;j++){if(v===BigInt(p)-1n){C.push([j,p]);break}if(v===1n)break;v=v*v%BigInt(p)}}
console.log(all.size,[...all].filter(p=>p%32===1).length,C.sort((a,b)=>a[0]-b[0]||a[1]-b[1]));
```

Three archive bridges: [minimum-norm Frobenius clock supports](https://github.com/eliottcassidy2000/math/commit/c49c85daa83076051bf3c0facc35c9b1263af70e) connects the actual support geometry and norm price; [signed Fermat spinor tree/Pythagorean compression](https://github.com/eliottcassidy2000/math/commit/0b4b3ba58d90c7d9fcaee84d4aee2d1becae7af5) retains named branches; [all-digit cyclotomic scalar norm fiber](https://github.com/eliottcassidy2000/math/commit/6085e1fc7cbe28b3d44ab3a3f46fc0f7dc0186cd) supplies the template of retaining full norm information rather than a residue bit. The exact support inequalities are the new contribution, not a primality proof for any unknown F_j.
