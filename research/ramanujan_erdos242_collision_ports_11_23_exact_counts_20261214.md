# Exact counts at the colliding companion ports 11 and 23

The [nongeneric minus-phase construction](https://github.com/eliottcassidy2000/abstract-structures/commit/47cdee7ce4d4ab383f2867e0f17a58d875dc71b4) prescribes counts when selected rows have private factor blocks. It leaves open rows where the companion identities force additional factors. The first natural collision, **23=2·11+1**, has a clean two-row calculation if those forced factors are retained instead of discarded. We get independent exact count families under Dickson and an unconditional example of the smallest pair in these families.

## Two count families

Work on the hard progression with p≡−1 at both 11 and 23. Put X_r=(p+r)/4. Consider denominators of exact form
```
X_11 = 3 · Q_11^a · Lambda_11^e · T_11,
X_23 = 2·3·11 · Q_23^b · Lambda_23^f · T_23,
```
where the named nonconstant primes at either row are distinct from the forced primes and p, Q_r≡1 and Lambda_r≡−1 modulo r, and zero exponents omit factors. In row 23 the hard phase forces 3, and the companion input phase at 11 forces 11 and an even X_23. Prescribe precisely the shown valuations.

The exact full row counts (counted as unordered triples) are
```
r=11: (2a+1) · (9k+2 if e=2k, or 9k+6 if e=2k+1);
r=23: (2b+1) · (27k+6 if f=2k, or 27k+20 if f=2k+1).
```
Each choice of the first pair of parameters and the second pair can be made independently; the claim about simultaneous infinitude is conditional below. The count formulas themselves are exact. They are not assertions that these two parametric lists exhaust all counts possible on the collision phase.

## Centered exponents

For N=pX_r, the row count is half the number of divisors D of N² with D/N≡−1 mod r. Inversion D↔N²/D swaps the other two denominators without fixed points (r is odd), and both exceed X_r. This is the same signed valuation read as in the [row-count lift](https://github.com/eliottcassidy2000/math/commit/d744190a908e2371d7c21235164ace5a8b991e3b). The Q factor supplies the independent odd multiplier.

At r=11, 3 has order 5, and T_11≡(−1)^(e+1). The exponent of 3, in {−1,0,1}, has to be zero. The p and T exponents each vary in {−1,0,1}; the Lambda exponent ranges over [−e,e]. For even e the p and T parity convolution has (even,odd) counts (5,4), giving total odd count 9e+4. For odd e the T coordinate has zero parity and its three choices give convolution (3,6), yielding 9e+3. Divide by two.

At r=23, 2 has odd order 11, 11≡−2⁻¹, 3≡2⁻³, and T_23≡(−1)^f·2. Use (u,v,w,z) in {−1,0,1} for the factors (2,11,3,T_23). The 2-exponent must vanish modulo 11, but u−v−3w+z lies between −6 and 6, so the condition is the literal equality u−v−3w+z=0. There are nine solutions: seven with w=0, one each with w=±1. Their sign exponent v+fz has parity counts (3,6) for even f and (5,4) for odd f. The p exponent supplies (1,2), while the Lambda exponent supplies (f+1,f) for even f or (f,f+1) for odd f. The total numbers with odd parity are 27f+12 and 27f+13, respectively. Again divide by two. In particular the baseline counts 2 and 6 reflect the extra forced factors, not a surviving version of the generic count-one construction.

## Shared-phase lifting and a finite check

Before any private markers, take p≡4208401 mod 14026320. This jointly imposes p≡1 mod 840, p≡1 mod 16 and mod 9, p≡21 mod 121, and p≡−1 mod 23. It makes v₃(X_11)=v₃(X_23)=1, v₂(X_11)=0, v₂(X_23)=1, and v₁₁(X_23)=1. Both denominators are units at every other prime dividing this modulus, except the 3 in the indicated factors; p is always a unit. For clarity, X_11 and X_23 are units mod 5,7,23, and X_11 is a unit mod 11.

Choose the nonomitted Q_r and Lambda_r as distinct private primes above 23 in the required reduced residue classes (Dirichlet). Impose their exact positive valuations at their own denominators by CRT, marking one extra residue digit to ensure the normalized cofactor is a unit. At the other denominator they cannot divide because X_23−X_11=3. The three linear forms p, T_11, T_23 on this augmented progression are admissible: at primes dividing the progression modulus they are all units by those checks; at any other prime at most three roots are excluded, and the primes 2 and 3 already divide the modulus. Each slope is positive, and the forms are nonproportional since the two offsets, and zero for p, are distinct. [Dickson's conjecture](https://pure.mpg.de/rest/items/item_3120569_5/component/file_3120570/content) yields simultaneous primes, with both counts and the collision companions retained. The private-exponent choices do not interfere with the shared valuations.

With all four exponents zero this already happens at **p=32261041**, with T_11=2688421 and T_23=122201 prime. Exact divisor enumeration gives two unordered triples at the first row and six at the second. The replay checks that example and the centered formulas across 520 exponent/neutral-multiplier pairs per port. This is a local count theorem and a conditional recurrence theorem, not a proof that arbitrary inputs have a successful row.

```js
function residueCount(r, factors){
 let a=new Map([[1,1]]);
 const pow=(x,e)=>{let y=1;for(;e;e>>=1,x=x*x%r)if(e&1)y=y*x%r;return y;};
 for(const [n,e] of factors){
   const g=(n%r+r)%r,t=new Map();
   for(const [x,f] of a)for(let j=-e;j<=e;j++){const y=x*pow(g,(j%(r-1)+r-1)%(r-1))%r;t.set(y,(t.get(y)??0)+f);}
   a=t;
 }
 return (a.get(r-1)??0)/2;
}
const counts11=e=>e%2?(9*e+3)/2:(9*e+4)/2;
const counts23=e=>e%2?(27*e+13)/2:(27*e+12)/2;
for(let e=0;e<=64;e++)for(let a=0;a<=7;a++){
 const u=residueCount(11,[[-1,1],[3,1],[1,a],[-1,e],[e%2?1:-1,1]]);
 const v=residueCount(23,[[-1,1],[2,1],[3,1],[11,1],[1,a],[-1,e],[e%2?-2:2,1]]);
 if(u!==(2*a+1)*counts11(e)||v!==(2*a+1)*counts23(e))throw Error(e+' '+a);
}
const p=32261041n;
const isprime=x=>{for(let i=2n;i*i<=x;i++)if(x%i===0n)return false;return x>=2n;};
if(![p,2688421n,122201n].every(isprime))throw Error('not prime');
function exact(r, f){
 const x=(p+r)/4n,N=p*x;let ds=[1n];
 for(const q of [p,...f])ds=ds.flatMap(d=>[d,d*q,d*q*q]);
 return ds.filter(d=>d<N&&(d+N)%r===0n).map(d=>[(N+d)/r,(N+N*N/d)/r]).map(([a,b])=>{if(a<=x||b<=a||4n*x*a*b!==p*(x*a+x*b+a*b))throw Error('invalid');return [String(x),String(a),String(b)];});
}
const A=exact(11n,[3n,2688421n]),B=exact(23n,[2n,3n,11n,122201n]);
if(A.length!==2||B.length!==6)throw Error('witness');
console.log({A,B});

```

## The two baseline minima characterize prime cofactors

On the unaugmented progression, put U=X_11/3 and V=X_23/66. They are coprime to their marked factors, are greater than 1, and satisfy U≡−1 mod 11 and V≡2 mod 23. Regardless of factorization, each admits the three centered ratios its whole value, 1, and its inverse. Using only these ratios gives the same baseline 2 and 6 decompositions as in the prime-cofactor computation. In fact **the first count equals 2 exactly when U is prime, and the second equals 6 exactly when V is prime**.

For row 23 the fixed skeleton on 2,3,11 covers every exponent of 2: u−v−3w for u,v,w in {−1,0,1} ranges over all integers from −5 to 5, a complete set mod 11. The p sign permits either sign at each exponent. Thus every additional centered ratio of a composite V supplies an extra successful centered vector. Inversion sends an additional ratio to another additional ratio, so this supplies an extra unordered decomposition.

For row 11, project residues to the order-five quotient by {±1} and label it with the image of 3 as unit. The fixed skeleton covers precisely quotient classes 0,±1, with both signs available from the p factor. If U=A·B with A,B>1, take the centered ratio A if its projected class is 0 or ±1. Otherwise its class is ±2, and the ratio A/B lands in ±1 because U projects to zero. Both are legitimate centered ratios (they correspond to divisors UA or A² of U²), and the chosen one is outside {U,1,U⁻¹}: A=B would make U a square, impossible for U≡−1 mod 11. This again gives an additional inverse pair. Accordingly the simultaneous baseline count pair (2,6) on this progression is not merely implied by, but equivalent to, primality of the two normalized cofactors for prime p.

In fact the equality test at row 23 extends to **every fixed positive valuation slice** in the [sharp-six theorem](https://github.com/eliottcassidy2000/math/commit/a015341bbbe8df32dfeb2ba47ca5c867034bceef) with nontrivial cofactor W: the complete marked skeleton contains the baseline 2,3,11 exponents and still covers every residue. Hence the full count exceeds the grouped-cofactor count C(h,u,v) by at least (τ(W²)−3)/2. In particular equality with the grouped count holds exactly when W is prime. This concerns equality with the slice-specific count, which need not be six.
