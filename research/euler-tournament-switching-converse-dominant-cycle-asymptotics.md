# Two fixed points dominate even self-converse tournaments up to switching

The [cycle-type formulas](https://github.com/eliottcassidy2000/math/commit/c61ce8f43118aea1f09e3c901246f4a327f628ad) give a sharp parity split. Write \(N_n\) for the number of tournament switching-isomorphism classes, \(S_n\) for the number fixed by converse, and \(m=\lfloor n/2\rfloor\). As \(m\to\infty\),
\[
 N_n\sim \frac{2^{\binom{n-1}{2}}}{n!},\qquad
 S_{2m}\sim (m+1)\frac{2^{m^2-m}}{2^m m!},\qquad
 S_{2m+1}\sim \frac{2^{m^2}}{2^m m!}.
\]
Moreover, almost every self-converse switching class admits a converse involution of the dominant type: two fixed vertices in even size, one in odd size, and all other cycles transpositions. The type frequencies refer to a uniformly sampled converse incidence, as explained below.

## Twisted sum

Let \(f\in\{0,1,2\}\) be the number of singleton cycles in an admissible converse permutation. Write the remaining lengths as \(2b_i\), \(1\le i\le c\), and \(M=\sum b_i=(n-f)/2\). Fix \(f\). The maximal benchmark is all \(b_i=1\). Its exponent in the normalized Burnside numerator exceeds the exponent for a general type by
\[
 (f-1)(M-c)+M(M-1)-2\sum_{i<j}\gcd(b_i,b_j)
 \ \ge\ (M+f-1)(M-c),
\]
using \(2\gcd(b_i,b_j)\le b_i+b_j\). Put \(d=M-c\). There are at most \(2^d\) possible types at fixed \(d\ge1\): the nonsingleton \(b_i\)'s come from partitioning \(d\) as a sum of the positive \(b_i-1\). At least \(M-2d\) of the \(b_i\)'s equal 1, so the ratio of the benchmark's \(z_\lambda\) to that of the type is at most \(2^d M^{2d}\) (use \(0!\) when \(M<2d\)). Thus the relative sum of nonbenchmark contributions is \(O(M^2 2^{-M})\), by a geometric series, uniformly for the three fixed choices of \(f\).

For \(n=2m\), the all-pair benchmarks with \(f=0,2\) have the **same** numerator \(2^{m^2-m}\). Their denominators are \(2^m m!\) and \(2^m(m-1)!\), so the two-fixed-point type has \(m\) times the mass of the fixed-point-free type. For \(n=2m+1\), \(f=1\) is compulsory and its all-pair benchmark has numerator \(2^{m^2}\). This proves both formulas for \(S_n\).

## Ordinary sum and uniqueness within self-converse classes

For completeness, compare an ordinary permutation with support of size \(s\ge2\) to the identity. At least
\(s(n-s)+\binom{s}{2}-s/2\ge s(n-2)/2\)
unordered pairs are moved. Every nontrivial pair orbit loses at least half its size relative to the identity's orbit count. The cycle-count correction to the numerator costs back at most \(s\), so the weight relative to the identity is at most \(2^{-s(n-2)/4+s}\) per permutation. There are at most \(n^s\) choices of a permutation on support \(s\). Summing gives a vanishing ratio. This proves \(N_n\)'s formula but by itself would not give uniqueness in the much rarer self-converse population.

For uniqueness, work directly with the twisted sum. On the set of labeled switching classes, a self-converse orbit with ordinary stabilizer size \(a\) has \(n!/a\) labeled classes, and each has exactly \(a\) converse permutations: these are a coset of the ordinary stabilizer. Thus total converse permutation incidence in each unlabelled class is exactly \(n!\). The preceding dominance result says the fraction of incidences contributed by benchmark cycle types tends to one. To force *uniqueness* one would additionally need to control multiple benchmark involutions. The dominance argument alone does not do this. What it proves is that almost every self-converse class **admits** a benchmark converse involution; also that a uniformly chosen converse incidence, or a uniformly chosen converse permutation after first choosing an unlabelled class uniformly, has the stated fixed-point distribution.
