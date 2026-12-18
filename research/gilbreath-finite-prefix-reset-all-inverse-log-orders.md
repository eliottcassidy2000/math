# The finite-prefix reset law to every inverse-log order

The [finite-prefix phase-reset theorem](https://github.com/eliottcassidy2000/math/blob/3c27575468210a65204900ef872cbae1cb1f4fbb/research/weil-gilbreath-finite-prefix-reset-second-term.md) gives R(N)=C N log log N + H N + o(N) on a fixed periodic tape. Here N counts selected windows, each eligible prime pays independently, and consecutive selected windows overlap or abut as in that theorem. The actual finite horizon adds an entire expansion. For every fixed m≥1,
```
R(N) = C N log log N + H N
     + N Σ_(j=1)^m J_j/(log N)^j + o(N/(log N)^m).
```
Use the previous notation A=10010q, k selected windows per period, d(a) the widest projected gap for unit a modulo A, and t_a=A/(k d(a)). Define
```
F_t(x)=floor(t/x) − (t/x)·1_{x≤1},  x>0.
J_j = (1/φ(A)) Σ_(a unit) ∫₀^∞ F_(t_a)(x) (−log x)^(j−1) dx.
```
Every J_j, unlike H, is unchanged on removing any fixed finite set of guard primes. The first is especially simple:
```
J_1 = (1/φ(A)) Σ_(a unit) t_a (log t_a + γ − 1).
```
For the first and new depth-ten tapes this coefficient is about **921.9742** and **911.2626**, respectively, per selected window. This third-order comparison is separate from the already observed improvement in C.

## Match the finite stopping times before applying prime asymptotics

Let ρ_p be the limiting reset rate of prime p, zero when discarded. Write B(N)=N Σ_(p≤N) ρ_p. The previous theorem's absolutely summable correction ρ_p−t_(p⁻¹)/p=O(p⁻²) for large p gives B(N)=CN log log N+HN+o(N/log^m N) for every fixed m. In fact the tail of the summable correction is O(1) after multiplication by N. For the reciprocal prime terms, partial summation of the [fixed-modulus prime number theorem with its classical error](https://www.math.tau.ac.il/~rudnick/courses/sieves2015/fixed%20progressions.pdf) gives an (O_A(e^{-c_A√(log N)})) remainder after subtracting the Mertens constant and the logarithmic main term (with a smaller fixed c_A if needed). All logarithms are natural.

Let Y=N/(log N)^K, K>m+1. The uniform O(1) bound on R_p(N)−Nρ_p from the finite-prefix theorem makes p≤Y contribute O(Y) to R−B, which is negligible. Above Y, each greedy segment has length p/t+O(1), where t=t_(p⁻¹); the error is independent of its starting phase. After j complete segments the endpoint is j p/t+O(j). Exactly j exits count as resets only if the jth segment ends strictly before the last window. Thus R_p(N) agrees with floor(tN/p) except when p lies within O(1) of tN/j for an integer j up to O((log N)^K). The bound on the exceptional radius follows by dividing the endpoint error by j; the offsets t run over one fixed finite bank. For p>Y these intervals are pairwise disjoint within each residue class once N is large, so each surviving ambiguity costs at most one reset. Their entire error is polylogarithmic, even when counting all integers instead of primes. Primes above a fixed multiple of N cost zero by the endpoint cardinality bound. Also, replacing Nρ_p by tN/p for Y<p≤N costs O(N/Y). Consequently
```
R(N)−B(N) = Σ_(p>Y, p∤A) F_(t_(p⁻¹))(p/N) + o(N/log^m N).
```

For x≥Y/N the bounded kernel has compact support and total variation O((log N)^K). Applying the same prime number theorem separately in each reduced residue class gives
```
Σ_(p>Y, p≡r mod A) F_t(p/N)
 = (N/φ(A)) ∫_(Y/N)^∞ F_t(x)/(log N+log x) dx + o(N/log^m N).
```
Indeed the uniform counting-function error over the support is exponentially small relative to N and is multiplied by at most the polylogarithmic variation. Expand the denominator: |log x|=O(log log N) on this range and each integral of |F_t(x)|·|log x|^j is finite. Restoring the deleted interval in any coefficient costs O((log N)^(−K)(log log N)^j) before the corresponding inverse-log prefactor. This proves the stated expansion.

For a compact way to evaluate the moments, for Re s>0 sum floor(t/x)=Σ_(n≥1)1_{x≤t/n}. Then
```
∫₀^∞ F_t(x) x^s dx = t^(1+s) ζ(1+s)/(1+s) − t/s.
```
The pole at s=0 cancels, and the integral is analytic near zero because F_t is bounded there. Its value at zero is t(log t+γ−1), and its (j−1)st derivative times (−1)^(j−1) is the coefficient integral. In particular the sign and value of the first inverse-log term depend on the full slope histogram, not merely on the mean C.

## Numerical replay

Per selected window, in the order depth eight, depth nine, original depth ten, new 38-reset depth ten:
- 8: C≈81.800681, J₁≈327.619797.
- 9: C≈86.272897, J₁≈350.092295.
- 10: C≈190.112288, J₁≈921.974155.
- 10: C≈188.296000, J₁≈911.262551.
Build O with the [periodic alphabet compiler](https://github.com/eliottcassidy2000/abstract-structures/blob/b31ed421b7d910dcf2a7f77e8bfc9926ba537ee2/abstract-concepts/gilbreath-periodic-hub-optimal-two-word-alphabet.md) and append:

```js
const gamma=0.5772156649015328606, tests=[[6,[38,101,37,75,61,16,92,64,56,100,56,27,92,40,87,25]],[5,[47,102,41,66,3,65,75,38,30,41,102,15,71,3]],[1,[17,3,15,102,40,72]],[1,[29,39,17,31,77,75]]];
const gcd=(a,b)=>b?gcd(b,a%b):a;
const result=tests.map(([k,w])=>{
 const A=10010*w.length,U=[...new Set(w.flatMap((id,i)=>O[id].map(o=>(o/6+10010*i)%A)))];
 const X=new Uint32Array(U.length),H=new Map();let phi=0;
 for(let a=1;a<A;a++)if(gcd(a,A)===1){
   for(let i=0;i<U.length;i++)X[i]=a*U[i]%A;
   X.sort();let d=A-X.at(-1);for(let i=1;i<X.length;i++)d=Math.max(d,X[i]-X[i-1]);H.set(d,(H.get(d)??0)+1);phi++;
 }
 let C=0,J=0;for(const [d,c] of H){const t=A/(k*d);C+=c*t;J+=c*t*(Math.log(t)+gamma-1);}
 return [w.length,k,phi,H.size,C/phi,J/phi];
});
const target=[327.619796881,350.092294614,921.974155326,911.262551496];
if(result.some((r,i)=>Math.abs(r[5]-target[i])>1e-6))throw Error("third coefficient");
console.log(result);
```

This costs separately optimized modular resets across primes. It says nothing about the existence of the physical infinite tape among actual consecutive primes.
