# Integral Smith classification of Boolean-root seed probes

The seminar's [characteristic-zero dimension theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1796874356192849) counts directions invisible to Boolean rooted derivatives. The integral classification adds a different defect: on every full-rank support block, the image is exactly the sublattice whose coordinate sum is divisible by the arity. Thus the same Boolean probes can have additional blind directions at the primes dividing the arity even when characteristic zero sees everything.

Use ordinary monomial coefficients and ordinary partial derivatives over \(\mathbb Z\); no multinomial denominators are introduced. For homogeneous degree \(q\), apply Boolean Möbius inversion to each derivative's values to obtain its multilinear coefficients. This is an integral unimodular row change. For a fixed monomial support of size \(s\ge1\), put \(e=q-s\ge0\), and write the exponents of that monomial as \(1+a_i\), with \(\sum a_i=e\). Root \(i\) contributes either to row \(Z_i\) for \(a_i=0\) (coefficient 1) or to row \(W_i\) for \(a_i>0\) (coefficient \(a_i+1\)). These rows belong to only that support: if the root is absent from the derivative support, add it back, and otherwise the support has not changed. Consequently the full map is the direct sum of the support blocks and some unused zero output rows.

For each block (with \(2s\) output slots) the complete Smith data is as follows; all nonzero invariants except the listed last one are 1.

| Support/extras | Rank | Last nonzero Smith invariant | Free output quotient rank |
|---|---:|---:|---:|
| \(e=0\) | 1 | 1 | \(2s-1\) |
| \(s=1,\ e\ge1\) | 1 | \(q\) | 1 |
| \(s\ge2,\ e=1\) | \(s\) | \(\gcd(s-1,2)\) | \(s\) |
| \(s=2,\ e=2\) | 3 | 2 | 1 |
| \(s\ge3,\ e=2\), or \(s\ge2,\ e\ge3\) | \(2s\) | \(q\) | 0 |

## Presenting the cokernel over the integers

Use generators \(\alpha_i,\beta_i\) for the output slots \(Z_i,W_i\) and add \(A=\sum_i\alpha_i\). The pure allocation \(a_i=e>0\) gives \(\alpha_i=A+(e+1)\beta_i\), so eliminate the \(\alpha_i\) and retain
\[
 (s-1)A+(e+1)\sum_i\beta_i=0.
\]
For any positive-extra support \(R\) of size \(t\ge2\), the column relation after this elimination is
\[
 (1-t)A-\sum_{i\in R}(e-a_i)\beta_i=0.
\]
If \(e\ge3\) and \(s\ge2\), subtract two consecutive allocations on the same pair. This gives \(\beta_i=\beta_j\) integrally, with **unit** difference coefficient, for every pair. For \(e=2,s\ge3\), the pair relations are \(A+\beta_i+\beta_j=0\); subtract two sharing a third endpoint to get the same equalities. In both cases, setting all \(\beta_i=\beta\) gives \(A=-e\beta\). Every higher-support relation is then automatic. The sole remaining relation is \(q\beta=0\). Since every original \(\alpha_i\) and \(\beta_i\) becomes that same generator, the quotient map is literally the sum of the row values modulo \(q\).

For \(e=1\) there are only the pure columns, and the remaining single relation has coefficient gcd \(\gcd(s-1,2)\), giving the stated Smith invariant and free rank. For \(s=e=2\), eliminate \(A=-\beta_1-\beta_2\) by the pair equation to leave \(2(\beta_1+\beta_2)=0\). For \(s=1\) or \(e=0\) read the only column directly. All presentations use integer row or column equivalence, not division by a nonunit.

## Modular consequences

Each block has exactly its rational kernel dimension plus one over \(\mathbb F_\ell\) if the listed invariant is divisible by the prime \(\ell\), and otherwise the same dimension. For example at arity six the extra blind dimension mod 3 is
\[
 n+\binom n2+\binom n3+\binom n4;
\]
mod 2 it has the additional summand \(\binom n5\) from the one-extra odd supports. This extra blindness is different from the [characteristic-zero squared Vandermonde witness](harmonic_boolean_seed_blind_space_all_types_vandermonde_20261210.md). It records an integral Euler divisor on each support, not new degrees of freedom over \(\mathbb Q\). The modular rank table was also checked by elimination for \(1\le s\le6\), \(0\le e\le6\), and primes \(2,3,5,7,11\) (210 blocks).

For the general setting of polynomial vanishing on finite coordinate sets, compare [On vanishing properties of polynomials on symmetric sets of the Boolean cube, in positive characteristic](https://arxiv.org/abs/2111.05445); the grouped derivative Smith computation above is specific to the homogeneous rooted probe.
