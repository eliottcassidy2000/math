# Two unequal complementary pairs hide radial escape through the entire trace window

**Theorem.** For every positive integer K there are four complex numbers of product one, stable as a multiset under reciprocal conjugation, whose power sums satisfy |p_k|<4 for every 1≤k≤K while K log(max |alpha|)=2033/1000. At each fixed nonarchimedean residue cardinality q this is realizable by generic spherical unitary GL(4) parameters for all sufficiently large K. This is a local obstruction to magnitude-only criteria, not a claim about a global automorphic representation.

## Exact construction

Set (a,b,beta)=(4066,2830,3503)/2000. Use exp((±a+i beta)/K) and exp((±b−i beta)/K). For t=k/K,

    |p_k|²/4 = G(t) = cosh²(at)+cosh²(bt)+2 cosh(at) cosh(bt) cos(2 beta t).

Product one and reciprocal conjugation are immediate. For the local realization, these are two unitary twists of spherical GL(2) complementary series with real exponents a/(K log q), b/(K log q), both in (0,1/2) for sufficiently large K. Their normalized induction is unitary; all ratios have modulus strictly between q^(-1) and q, so the principal series is irreducible and generic. See [Tadić, Spherical unitary dual](https://aif.centre-mersenne.org/articles/10.5802/aif.1046/).

## Finite certificate for a continuous window

Write u=t². Expand G−4 using one-half times the sum of cosh(2at), cosh(2bt), and twice each real cosh((a+b+2i beta)t), cosh((a−b+2i beta)t), minus 3. All four arguments have modulus less than 5 before multiplying by t (check the integer squares). Keep powers u¹ through u¹². The remaining terms are bounded above by 4·5²⁶u¹³/26!, since the absolute weights sum to 3, and consecutive majorants have ratio at most 25/(27·28). Divide by u, including the remainder majorant: the resulting degree-12 polynomial has all Bernstein coefficients strictly negative. A Bernstein basis is a nonnegative partition of unity on [0,1], so G(t)<4 for 0<t≤1. Below is an exact replay with no floating point.

```js
function fac(n){let x=1n;for(let i=2n;i<=BigInt(n);i++)x*=i;return x;}
function cp(a,b,n){let x=1n,y=0n;for(let k=0;k<n;k++)[x,y]=[x*a-y*b,x*b+y*a];return x;}
const m=12,D=2000n,a=4066n,b=2830n,c=3503n,L=2n*D**24n*fac(24)*fac(26), A=[];
for(let k=1;k<=12;k++)A.push(((2n*a)**BigInt(2*k)+(2n*b)**BigInt(2*k)+2n*cp(a+b,2n*c,2*k)+2n*cp(a-b,2n*c,2*k))*(L/(2n*D**BigInt(2*k)*fac(2*k))));
A.push(4n*5n**26n*(L/fac(26)));
function choose(n,k){return fac(n)/(fac(k)*fac(n-k));}
const den=A.reduce((p,_,j)=>p*choose(m,j),1n);
for(let i=0;i<=12;i++){const q=A.slice(0,i+1).reduce((s,x,j)=>s+x*choose(i,j)*(den/choose(m,j)),0n); if(q>=0n)throw Error("Bernstein coefficient "+i);}
console.log("13 strictly negative Bernstein coefficients");
```

## One extra reading detects the construction

Whenever the four parameters consist of pairs exp(±r+iθ), exp(±s+iφ), the trace of the second exterior power at power K, after division by exp(iK(θ+φ)), is

    4 cosh(Kr) cosh(Ks) + 2 cos(K(θ−φ)).

The phase divided out has modulus 1; no choice of branch or determinant normalization is needed. Thus |tr(wedge² A^K)|≤6 forces cosh(Kr)cosh(Ks)≤2, in particular K max(r,s)≤arcosh(2). In the displayed construction the exterior-square trace violates 6: already cosh(a)≥1+a²/2>3 and cosh(b)≥1. In this model the ordinary trace can suppress radial growth by destructive interference between the two pairs; the exterior-square observable changes the interference into one bounded term plus one positive product. This is a restriction for the **two reciprocal-pair model**, not for tuples with just one escaping pair and unmatched unit roots.

[Predecessor: equal and unequal local pairs](https://github.com/eliottcassidy2000/abstract-structures/commit/1a5e196bd6c963f754892fd5b4b847d29e8ebb8a).
