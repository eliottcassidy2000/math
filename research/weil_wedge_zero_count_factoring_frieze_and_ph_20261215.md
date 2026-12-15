# Exact zero counts in the one-eighth wedge are equivalent to integer factorization

The [signed wedge archive](https://github.com/eliottcassidy2000/math/blob/1e1a2a7f50e16ea3ead380b056ce9931c76841e9/05-knowledge/results/eighth_wedge_xor_octonion_schoenfeld_20261206/replay.js) treats nonzero colors. At the singular color \(ab=0\), remove both axes and retain the diagonal correction. Exact counts on this folded wedge, queried at polynomial-bit even powers, recover the full factorization in deterministic polynomial oracle time. This does not give a fast algorithm for the count.

## Folded count

For odd \(n>1\) let \(Z(n)\) count pairs \(1\le a\le b\le(n-1)/2\) with \(n\mid ab\). Put \(U(n)=\sum_{a\bmod n}\gcd(a,n)\) and \(B(n)=\prod_{p^e\parallel n}p^{\lfloor e/2\rfloor}\). Then
\[
8Z(n)=U(n)-2n+1+2(B(n)-1).
\]
Each full row has \(\gcd(a,n)\) zero products. The axes contribute \(2n-1\). Independent signs on nonzero entries are free for odd \(n\), so first divide by four. After that, swapping has \((B(n)-1)/2\) fixed pairs: the nonzero square-zero residues modulo sign. Averaging the identity and swap gives the formula. For distinct odd primes \(n=pq\), it reduces to \(4Z=(p-1)(q-1)\); one exact count gives \(p+q=n+1-4Z\) and hence the factorization under that promise.

## Even-power interpolation

Strip 2 and all prime factors at most \(L=\lceil\log_2 N\rceil\) by trial division; call the remaining odd cofactor \(m\). If \(m=1\), stop. Ask for \(Z(m^t)\) at \(t=2,4,\ldots,2L\). At those powers \(B(m^t)=m^{t/2}\) is known without factoring. The gcd sum is multiplicative by CRT and \(U(p^j)=p^j+j(p-1)p^{j-1}\), by grouping residues according to their p-adic valuations. Therefore the recovered values \(U(m^t)/m^t\) are samples of
\[
 F(T)=\prod_{p^e\parallel m}(1+e(1-1/p)T).
\]
The constant term 1 and the \(L\) samples determine \(F\), whose degree is at most \(L\). All moduli have \(O(L^2)\) bits, and rational interpolation has polynomial bit complexity by the ordinary Lagrange formula with common denominators. Factor the *rational polynomial* by the [Lenstra–Lenstra–Lovász algorithm](https://doi.org/10.1007/BF01457454). Normalize each linear factor to constant term 1. Since \(1\le e\le L<p\), its slope in lowest terms has denominator \(p\) and numerator \(e(p-1)\), recovering \(e\). Conversely the prime factors give \(U,B,Z\) directly in polynomial time. Approximate counts and a color-existence query are different inputs.

## Frieze and released comparison

The [odd-frieze archive](https://github.com/eliottcassidy2000/math/blob/c04cde2db2cacb2f7fdb1f173619cb8bce8e4a00/05-knowledge/results/moore57_fermat17_boundary_and_odd_friezes_20261208.md) uses \(M(x)=\begin{pmatrix}x&-1\\1&0\end{pmatrix}\) and its trace. The two-entry continuant \((M(a)M(b))_{11}=ab-1\) locates the zero color at the marked value \(-1\bmod n\); the trace reads \(ab-2\) instead. This does not glue the wedge into a positive closed frieze.

For a fixed row the kernel of multiplication by \(a\) on \(\mathbb Z/n\) has local length \(\min(v_p(a),v_p(n))\), taking \(v_p(0)=\infty\). The local lengths give \(\log\gcd(a,n)\) with weights \(\log p\). The wedge forgets the row marks and sums exponential, not logarithmic, weights. Varying the modulus through powers makes the aggregate recover global factor data in this particular rank-one family. Compare the [released finite-lattice comparison audit](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2ac8bcd3c1f5fc97a900daf2a715b228628d0040/notes/finite-lattice-adelic-degree-and-intersection-obstruction.md), which retains named local lengths. The wedge does not reconstruct the general comparison object or an absolute shtuka.

## Boolean complexity boundary

The language “\(n\ge2\) has a prime divisor at most \(b\)” is in \(NP\cap coNP\): a yes certificate supplies a prime divisor; a no certificate supplies the complete prime multiset, verified by multiplication and [AKS primality](https://annals.math.princeton.edu/2004/160-2/p12), with every factor \(>b\). Binary search and repeated division recover full factoring with that language. The count-threshold language for \(Z\) is also in \(NP\cap coNP\): the prime multiset verifies its exact value and hence either answer. Its output has polynomial bit length, so binary search on the threshold recovers the exact count.

For any \(A\in NP\cap coNP\), \(NP^A=NP\): guess the query/answer transcript and certify each answer, including no answers. Complementation and iteration give \(PH^A=PH\), with no assumption of a hierarchy collapse. This is a Boolean comparison, not a transfer from a matrix multiplication exponent or an arithmetic circuit conjecture. No verified identification of the local label MC3 is assumed.

## Exact replay

```js
console.log((()=>{
const gcd=(a,b)=>b?gcd(b,a%b):a;
function split(n){const a=[];for(let p=2;p<=n;p++){if(n%p)continue;let e=0;while(n%p===0){n/=p;e++}a.push([p,e]);}return a;}
function C(n){let z=0;for(let a=1;a<n;a++)z+=gcd(a,n);return z+n;}
function direct(n){let z=0;for(let a=1;a<=n/2;a++)for(let b=a;b<=n/2;b++)z+=+(a*b%n===0);return z;}
function formula(n){let U=1,B=1;for(const [p,e] of split(n)){U*=p**e+e*(p-1)*p**(e-1);B*=p**Math.floor(e/2);}
return (U-2*n+1+2*(B-1))/8;}
let a=0,b=0;
for(let n=3;n<=399;n+=2){if(direct(n)!==formula(n))throw Error(n);a++;}
for(let n=3;n<=23;n+=2)for(const t of [2,4]){const k=n**t,F=split(n).reduce((q,[p,e])=>q*p**(t*e-1)*(p+t*e*(p-1)),1);
if(F!==C(k)||8*formula(k)!==F-2*k+1+2*(n**(t/2)-1))throw Error([n,t]);b++;}
return {directCases:a,poweredCases:b};
})());
```
