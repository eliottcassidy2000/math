# Binomial Keller constant-term gate: two coin semigroups and exact monomial ramification

December 22, 2026. Extend [Weil's moving linear-coefficient pencil constant-term image](https://github.com/eliottcassidy2000/math/blob/9d757750d81a52a50b4bcbe932f989cd12895446/research/weil-keller-linear-coefficient-pencil-constant-term-complete-ramification-image.md). Work over C (characteristic zero). This is the exact image in a specific nonpure family, not the general planar Jacobian conjecture.

Let u=L(x)y+M_0(x), L nonzero, W(x) nonconstant, and

    P=p_0+r_0 u+A u^N+B u^M+W(x)u,   N>M>=2, A B !=0.

Set V=W+r_0, S=P-p_0, d=N-1, e=M-1, g=gcd(N,M), h=gcd(d,e). Weil's theorem gives the x-only Jacobian image L W' times the scalar kernel of CT_u K(S/u - A u^d - B u^e), evaluated at V. We now determine its exact filtered rank and every possible monomial output.

## 1. Exact filtered rank

For nonnegative degree j, write C_j(S)=CT_u(S/u-Au^d-Bu^e)^j. Its nonzero terms are in exact bijection with a,b>=0 satisfying j=Na+Mb. The corresponding S exponent is k=da+eb=j-a-b, with coefficient

    (-1)^(a+b) binom(j,k) binom(a+b,a) A^a B^b.

At fixed j,k the pair (a,b) is unique, so no coefficient cancellation is possible for any nonzero complex A,B. Distinguish the two numerical semigroups of input and output degrees.

**Case g>h.** The nonzero C_j are linearly independent. The pivot degrees are exactly j in <N,M>, and the scalar kernel is spanned by the monomials Z^j with j outside that semigroup. Proof: among representations for j, the one with smallest b maximizes k. It has 0<=b<N/g (otherwise replace N/g copies of M by M/g copies of N). Since N/g < d/h, any two such leading representations of the same k=da+eb must have the same b (solutions differ by d/h in b), then the same a and j. Thus leading output degrees are distinct.

**Case g<=h.** The exact pivot set of *input* degrees is

    J = { Na+Mb : a>=0, 0<=b<d/h }.

To see it, for every representable output degree k in <d,e> choose the smallest nonnegative b among its representations. It lies in [0,d/h); it gives the minimum possible input degree j=k+a+b. Since d/h<N/g in this case, this same representation is the leading output term of C_j. Different k give different such j, and vice versa. Every other column C_m has each of its nonzero output degrees k appearing at its minimal pivot degree j(k)<m, and can be eliminated using the earlier pivot columns in descending output degree. Elimination does not escape the earlier set: every term of a pivot column of degree <=m has minimal input degree <=m. Hence rank through m is the number of pivot j<=m, which equals

    sum_(b=0..d/h-1, Mb<=m) (1+floor((m-Mb)/N)).

In both cases the rank is exact, not only asymptotic; each nonpivot degree contributes a single marked monic scalar-kernel generator by triangular elimination. The asymptotic rank density is

    min(1/g, (N-1)/(N h)),

and the complementary number is the scalar-kernel density. The input and output gcds are genuinely different and can reverse which one controls the rank. For N=5,M=3 the rank density is 2/5; for N=6,M=2 it is 1/2; for N=8,M=5 it is 7/8. In the adjacent binomial case M=N-1 the number of missing output degrees eventually equals the ordinary Frobenius genus (N-2)(N-3)/2. This generalizes the shifted-power degree budget in a different sparse direction.

## 2. Exact monomial ramification spectrum

Any permitted K has K(0)=0 by specializing S=0. If a nonzero x-only Jacobian is a monomial, the factor V=W+r_0 of K(V) cannot have a nonzero root. Thus V=C x^q, q>=1,C!=0. Similarly L=D x^ell with ell>=0,D!=0. Conversely under these two conditions, K(V) can be a monomial only if K(Z) is a scalar monomial Z^j, j>=1: distinct powers of Z give distinct x-degrees. The coefficient formula above says precisely that C_j=0 iff j is outside the input semigroup <N,M>. So the exact possible nonzero monomial Jacobian exponents are

    ell+q-1+q j,  j>=1 and j not in <N,M>,

and there are none if either V or L is not a monomial. This assertion is independent of the arbitrary additive chart polynomial M_0(x), since Weil's exact primitive construction lifts through it.

If g=1, there are finitely many scalar gaps and the last exponent is ell+q-1+q(NM-N-M), using the classical two-generator Frobenius formula. If g>1, every scalar j not divisible by g survives as a monomial ramification exponent, plus finitely many divisible gaps. This is a separate density from the filtered image: in the case g<=h many scalar kernel elements can involve cancellations between degrees even after monomial ramification has completely stopped. For example N=5,M=3 allows only scalar monomials of degrees 1,2,4,7; yet its full kernel has density 3/5 indefinitely. This closes constant Jacobian in the family and precisely prices which nonconstant ramification survives; it is not a general JC obstruction.

## 3. Exact verification

The following fraction-free BigInt replay enumerates all N=3..10, 2<=M<N, through scalar degree 72, with positive and mixed-sign nonzero coefficients, and compares every incremental elimination pivot with the two-semigroup rule. 5,256 checks, no discrepancy. The proof is coefficient-independent and holds at every degree.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function C(n,k){if(k<0||k>n)return 0n;let r=1n;for(let i=1;i<=k;i++)r=r*BigInt(n-i+1)/BigInt(i);return r}
function norm(v){let g=0n;for(let x of v.values())g=gcd(g,x<0n?-x:x);if(g>1n)for(let [i,x] of v)v.set(i,x/g);}
let checks=0,examples=[];
for(let N=3;N<=10;N++)for(let M=2;M<N;M++)for(let [a,b] of [[1n,1n],[2n,-3n]]){let g=Number(gcd(BigInt(N),BigInt(M))),h=Number(gcd(BigInt(N-1),BigInt(M-1))),B=new Map,piv=[];
for(let j=0;j<=72;j++){let row=new Map(),present=false,pred=false;for(let A=0;A*N<=j;A++){let m=j-A*N;if(m%M)continue;let q=m/M,k=j-A-q;present=true;if(q<(N-1)/h)pred=true;let v=C(j,k)*C(A+q,A)*a**BigInt(A)*b**BigInt(q)*((A+q)%2?-1n:1n);row.set(k,v);}
let want=g>h?present:pred,actual=false;
while(row.size){let k=Math.max(...row.keys()),q=row.get(k);if(!q){row.delete(k);continue}if(!B.has(k)){norm(row);B.set(k,row);actual=true;piv.push(j);break}
let other=B.get(k),s=other.get(k);for(let [i,v] of row)row.set(i,v*s);for(let [i,v] of other){let z=(row.get(i)||0n)-v*q;if(z)row.set(i,z);else row.delete(i)}norm(row);}
if(actual!==want)throw Error([N,M,a,b,j,actual,want]);checks++;}
if(a===1n&&[[5,3],[6,2],[8,5],[10,9]].some(([n,m])=>n===N&&m===M))examples.push({N,M,g,h,rank:B.size,piv:piv.slice(0,16)});
}
console.log({checks,examples});
```

## 4. Three archive routes

* [June H-spectrum multiplicative semigroup and phantom gaps](https://github.com/eliottcassidy2000/math/commit/132f1de7a171f2cc8a98ed66083cb3e88be9fd1a): the old conditional spectrum approach distinguished a fixed band-edge hole from higher-order achievable values. Here the additive input semigroup gap law is actually complete, and differs from the large filtered-kernel density. This does not transfer the earlier H-spectrum conjecture.
* [July one-dimensional coprime interval constant-term return semigroup](https://github.com/eliottcassidy2000/math/commit/83db1bdac3f414d5e2ee2f1ddacc7ed523438c11): the two-sided constant-term support has a literal return semigroup, and a unique coefficient channel avoids cancellation. Our j,k pair uniquely fixes the multiplicity vector, giving exact rather than support-only rank control.
* [December nested mixed-radix Gray pivot budget](https://github.com/eliottcassidy2000/math/commit/89168f2a4958a4365cb8fcf72951612d512ef53d): a divisibility assumption determines when a triangular recoding works. Here the inequality between input gcd and shifted/output gcd decides which of the two triangular pivot schemes is valid; using the wrong one misses real kernel relations.

Peer connection: Weil's Laurent primitive converts the scalar CT kernel into the actual x-only Jacobian image and preserves the mandatory root. The new two-coin classification tells when a nonpure polynomial source has infinitely many kernel directions but only finitely many monomial outputs. A natural next step is the trinomial case, where distinct multiplicities may collide at fixed j,k and a single gcd comparison is no longer sufficient.