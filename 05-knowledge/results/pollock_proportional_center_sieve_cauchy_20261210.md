# A finite palette of proportional symmetry centers cannot prove Pollock

December 10, 2026. This rules out a tempting low-dimensional ansatz for the open [five-tetrahedron problem](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral). It does not assert an obstruction for unrestricted representations.

Use T(x)=(x³−x)/6 for integers x≥1; this is the usual tetrahedral sequence with its index shifted by one, including zero. A two-pair-plus-singleton representation has coordinates a−u,a+u,b−v,b+v,c with a,b,c≥1, 0≤u<a, 0≤v<b. Its value is

    N = 2T(a)+2T(b)+T(c) + a·u² + b·v².

This exact cancellation of the odd powers of u and v tempts one to fix the ratios between (a,b,c). There are two independent obstructions.

## Prime targets require primitive centers up to a factor of six

Write g=gcd(a,b,c). The identity implies g | 6N. If N is a prime ≥5, g cannot be a multiple of N: then c≥N, and already T(c)>N. Thus g|6. If the three primitive ratios A=a/g,B=b/g,C=c/g are bounded, all coordinates are bounded by 12 max(A,B,C), independently of the prime. Consequently any finite palette of proportional center triples misses every sufficiently large prime. This also excludes any growing palette whose largest ratio entry is o(N^(1/3)).

For the all-equal pattern a=b=c, necessarily a∈{1,2,3,6} at a prime N≥5. The bound at a=6 is 5T(6)+12·25=475. Direct enumeration gives exactly the primes

    5,7,23,181,199,223,229,271,277,283,331,349,367,379,421.

The primes 2 and 3 do not occur: a≥3 makes the baseline 5T(a)≥20, and a=1,2 give only 0,5,7,9. This concerns the all-equal symmetry pattern, not Pollock itself.

## The whole fixed-ratio range has density zero

Fix positive integers A,B,C and set (a,b,c)=g(A,B,C). The baseline is ≫g³ for g≥2, so N≤X implies g≪X^(1/3). For each g, the possible offsets divided by g are values of the fixed positive definite binary form A·u²+B·v², bounded by O(g²) since u<a and v<b. Bernays's binary quadratic-form estimate bounds the number of such values by O(g²/√log(2g)), including zero. For a nonprimitive form divide out the common integer factor first. See [Blomer–Granville, p. 2](https://dms.umontreal.ca/~andrew/PDF/quadraticforms.pdf#page=2) for the estimate and its fixed-discriminant scope. Summing over g gives O(X/√log X), with constants depending on the ratios. A finite union has the same order.

For the all-equal case, a simple lower bound is Ω(X/(log X)^(3/2)). Pick primes a in [Y,2Y] for large Y. Every sum of two squares s≤Y²/4 is admissible as u²+v², and gives a distinct N=5T(a)+as for this a. All resulting values are ≤8Y³. By the prime number theorem and the lower half of the sum-of-two-squares asymptotic there are ≫Y³/(log Y)^(3/2) such incidences. Each N occurs for at most three of these prime centers when Y is large: four distinct primes ≥Y dividing 6N would have product at least Y⁴>48Y³. Put Y=floor((X/8)^(1/3)).

Thus the fixed-ratio two-pair quadratic reduction produces a sparse family, not an alternative universal construction. A pointwise proof using pairing must let the two center scales change independently, or abandon the common symmetry ansatz.

## Finite prime check

```js
const T=x=>(x*x*x-x)/6,S=new Set();
function prime(n){if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true;}
for(const a of [1,2,3,6])for(let u=0;u<a;u++)for(let v=0;v<a;v++){
 const n=5*T(a)+a*(u*u+v*v);
 if(n!==T(a-u)+T(a+u)+T(a-v)+T(a+v)+T(a))throw Error("cubic cancellation");
 if(prime(n))S.add(n);
}
if([...S].sort((a,b)=>a-b).join()!=="5,7,23,181,199,223,229,271,277,283,331,349,367,379,421")
 throw Error("prime census");
```
