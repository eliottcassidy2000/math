# Quartic offsets have only one genuine large-prime exception

Extend the [cubic prime wheel](./heraclitus_gilbreath_cubic_prime_wheel_complete_admissibility_20261214.md). A genuine quartic over an odd prime field can permute its residues only at \(p=3\) or \(7\). At seven, after translation, scaling and removing its constant, its exact permutation forms are \(x^4+3x\) and \(x^4-3x\). Thus above seven it is only the primes that **lower the degree** that need checking. There is an unconditional consecutive-prime seed with a zero fourth row and locally admissible quartic continuation.

## Complete wheel test

For an integral offset polynomial \(F(j)=A j^4+B j^3+C j^2+D j+E\), \(A\ne0\), omit a constant and translate to a monic depressed quartic \(x^4+ux^2+vx\) at any odd prime not dividing \(A\). Its finite packets at consecutive inputs are admissible at that prime exactly when the full image misses a residue (when discussing every finite packet). The genuine-quartic exceptions are:
- \(p=3\): since \(x^4=x^2\) as functions, the image is full exactly if \(u=-1,\ v\ne0\);
- \(p=7\): it is full exactly if \(u=0,\ v=\pm3\);
- every other odd prime: it is not full.

At primes dividing \(A\), use the degree at most three test, or inspect the finite list of residues. At two, check that \(A+B+C+D\) is even. For a rational-coefficient integer-valued polynomial, reduction works as usual where the denominator is invertible; for a prime \(p\) in the denominator, with common denominator valuation \(h\), test \(p^{h+1}\) consecutive inputs in the original integer-valued polynomial. This is a period mod \(p\), by substituting \(j+p^{h+1}\) in its integral numerator.

For the quartic restriction, a permutation \(f\) has \(\sum_x f(x)^m=0\) for \(1\le m<p-1\). If \(p\equiv1\bmod4\), take \(m=(p-1)/4\); the unique contribution at degree \(p-1\) is its monic leading term, a contradiction. If \(p=4k+3\ge7\), take \(m=k+1\). The coefficient of \(x^{p-1}\) is \(mu\), hence \(u=0\). For \(p>7\) take \(m=k+2\); the degree is \(p+5<2(p-1)\) and that coefficient is \(\binom m2 v^2\), so \(v=0\), again impossible by evenness. At seven test \(v=0,1,2,3\) up to sign: only the last gives seven distinct residues. This proof uses power sums rather than a classification theorem.

## An actual prime seed and its exact arithmetic continuation

The consecutive primes
\[
 42{,}372{,}763,\ 42{,}372{,}767,\ 42{,}372{,}773,\ 42{,}372{,}787,\ 42{,}372{,}821,\ 42{,}372{,}893
\]
have offsets \(F(j)=(j^4-2j^3+3j^2+14j)/4\) at \(j=0,\ldots,5\). Their half-gaps are \((2,3,7,17,36)\), then \((1,4,10,19)\), \((3,6,9)\), \((3,3)\), and \((0)\). This is not a cubic hidden inside the quartic case. The polynomial is integer-valued and even (check the numerator modulo 8). Its images modulo \(2,3,5,7\) are respectively \(\{0\},\{0,1\},\{0,3,4\},\{0,2,3,4,5\}\), and at every larger prime it has genuine degree four. Hence all its finite packets are locally admissible. Positive initial finite differences give a positive increasing continuation; the next forward difference of the half-gaps is identically zero at order four. Realizing any fixed larger packet on consecutive primes remains conditional on Dickson, using the separate CRT cover of omitted internal offsets; it is not an actual anchored wall statement.

## Two-end wheel corollary

For \(N\ge9\) fixed middle quartic offsets and two movable endpoints, the only two-hole coupling primes are \(3,5,7\), and possibly \(N+2\) if prime and the quartic **drops degree and permutes** there. At \(p\ge11\) a nonpermutation polynomial of degree at most four must miss at least three values: otherwise the one or two missing entries and the same number of repeated entries have matching first and second power sums, since \(2\deg(f)<p-1\). These sums uniquely determine such a multiset (two is a unit), a contradiction. Any truncated image also misses at least three. If it permutes, exactly two holes require exactly \(N=p-2\) fixed labels. Past \(N+2\), mere cardinality excludes coupling. Prime 2 has at least one fixed label and cannot leave two holes. One-hole constraints act separately. The [two-hole inclusion rule](https://github.com/eliottcassidy2000/math/blob/c0e56c33003abb2920230379314814fa94ed38ac/research/gilbreath_multi_hole_prime_gluing_rank_and_integral_stability_20261214.md) thus again gives rank at most \(3^4=81\) for the joint wheel filter.

This upper bound is sharp: choose a prime \(P\ge11\), take \(N=P-2\), and use coefficient CRT to prescribe a polynomial equal to \(0\) mod 2 and 3, \(j^2\) mod 5, \(j^4+j^2+j\) mod 7, and \(j\) mod \(P\). Take positive coefficient representatives (in particular positive leading coefficient) to make the offsets increasing on nonnegative inputs. The first three odd images leave exactly two holes, and the truncated linear permutation does at \(P\). Ordinary CRT on the two endpoint residues makes the local rank-three blocks independent. The corresponding rank is a statement about the local filter, not the number of prime realizations.

The atlas's CRT coupling card motivated keeping both ends together, its codebook wheel note distinguishes admissible from observed, and the Pascal-ray card motivates treating the fourth row as a finite-difference object rather than a frequency statement.

~~~js
const p=[42372763,42372767,42372773,42372787,42372821,42372893];
const prime=x=>{if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;};
const F=j=>(j**4-2*j**3+3*j*j+14*j)/4;
const found=[];for(let q=p[0];q<=p.at(-1);q++)if(prime(q))found.push(q);
if(String(found)!==String(p)||p.some((q,j)=>q-p[0]!==F(j)))throw Error("fixture");
for(const [p,T,size] of [[2,8,1],[3,3,2],[5,5,3],[7,7,5]]){
  if(new Set(Array.from({length:T},(_,j)=>F(j)%p)).size!==size)throw Error("wheel");
}
~~~
