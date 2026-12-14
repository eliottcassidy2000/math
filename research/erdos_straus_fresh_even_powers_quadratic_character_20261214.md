# A quadratic-character obstruction to fresh even powers in Type II

Use the [exact fixed-prefix terminal criterion](https://github.com/eliottcassidy2000/math/blob/9fde635800083cf2605ba4ca4e250ef3cd898e94/research/erdos_straus_composite_first_type_ii_prefix_compatibility_20261214.md): with \(D=mY-1\), \(L=\operatorname{lcm}_{1\le v<Y}(mv-1)\), and \(g=(D,L)\), the class \(p\equiv1\bmod mL\) admits a first Type II row \(Y\) exactly when there are coprime \(a,c>0\) with \(ac\mid Y\) and \(g\mid a+c\).

**For \(m=4\), a fresh prime power of even exponent can never be the terminal power.** In particular, using the known exclusion of fresh exponent ≥3 for all sufficiently large successful rows, the large successful \(m=4\) terminals are exactly:
- \(D=q\) prime, necessarily \(q\equiv3\bmod4\);
- \(D=3q\) with \(q>3\) prime, \(q\equiv1\bmod4\), and \(Y=(3q+1)/4\) having a prime divisor \(2\bmod3\).

This is a classification in the fixed \(+1\) full-prefix class and only for Type II. It is not a proof of the Erdős–Straus conjecture.

### The terminal divisor graph cannot cross the character split

If \(q^{2e}\Vert D\) is fresh, its cofactor \(s=D/q^{2e}\) must be the least positive multiplier for \(s q^{2e}\equiv-1\bmod m\). A smaller multiplier would give an earlier row divisible by \(q^{2e}\). For \(m=4\), \(q\) is odd and \(s=3\). Thus \(Y=(3q^{2e}+1)/4\) is odd and \(3\nmid Y\). If \(\ell\) is any prime dividing \(Y\), then \(\ell\nmid q\) and \((3q^e)^2\equiv-3\bmod\ell\). Equivalently \(X^2+X+1\) has a root mod \(\ell\) (use \(X=(-1+3q^e)/2\)); this root is not 1 since \(\ell\ne3\). Consequently \(\ell\equiv1\bmod3\). Every divisor of \(Y\) is therefore \(1\bmod3\), making \(a+c\equiv2\bmod3\), never zero. But \(3\mid g\), as 3 is the very first row modulus and \(Y>1\). This is incompatible even before the shared \(q\)-power is priced.

For the large-terminal classification, each successful large \(Y\) has one fresh power by the [fresh-power restriction](https://github.com/eliottcassidy2000/math/blob/9fde635800083cf2605ba4ca4e250ef3cd898e94/research/erdos_straus_composite_first_type_ii_prefix_compatibility_20261214.md). Its exponent must now be one. The least multiplier of \(q\) is either 1 or 3. In the composite case, \(g=3\), and a pair sums to zero mod 3 iff one side is \(2\bmod3\). This is witnessed by a single prime factor \(2\bmod3\) when present; conversely such a factor must exist in that side. In the prime case \(g=1\), so the pair \((1,1)\) works.

### A general character obstruction and a nearby non-obstructed square

More generally, write \(D=sQ^2\), with \(s\) the fresh-power cofactor, and let \(\Delta<0\) be the fundamental discriminant of \(\mathbb Q(\sqrt{-s})\). Suppose \(|\Delta|\mid g\), and that either \(Y\) is odd or \(\chi_\Delta(2)=1\) for the quadratic Dirichlet character \(\chi_\Delta\). Every odd prime \(\ell\mid Y\) is coprime to \(sQ\) and has \(-s\) a square mod \(\ell\), so \(\chi_\Delta(\ell)=1\). The hypothesis also treats any factor 2. Hence all \(a,c\mid Y\) have character \(+1\). The congruence \(a=-c\bmod|\Delta|\) would instead force opposite characters, since \(\chi_\Delta(-1)=-1\). This obstruction depends on the cofactor and the overlap with the prefix; it does not prohibit all fresh squares.

For example \(m=5\), \(D=7^2\), \(Y=10\) gives \(a=2,c=5\) and \(g=7\). Exact trial division gives the prime \(p=77636318761\) in the common class \(1\bmod3375492120\) and in class \(29\bmod49\). Direct integer multiplication verifies
\[
 5/p=1/15844146686+1/776363187610+1/3075203056525844440115.
\]
The full-prefix criterion excludes rows 1 through 9. This isolates the difference between the \(m=4\) cofactor character and the neighboring \(m=5\) square, not just the presence of a fresh prime. An exhaustive primitive-pair check for odd primes below 1500 and \(4\le m\le28\) also found \(m=5,q=47,Y=442,(a,c)=(13,34)\). That finite search is not a finiteness assertion for other \(m\).

The reusable graph move is to label each terminal divisor by a multiplicative character. The required complement map \(c\mapsto-c\) reverses that character, while the physically possible divisors live entirely on one side. This is a categorical exclusion of terminal pairs, distinct from estimating how many rows a prefix sieve can cover.
