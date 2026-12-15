# Exact multiplicative guard for points versus hyperplanes in every projective rank

The [Fano source audit](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3960402e68d87476d4fc2e033450c769c09559bb/sources/heraclitus-project-zeros-fano-multiplication-tensor-dyadic-tradeoff-20261215.md) identifies what the Project Zeros inversion actually uses: class invariance, not a multiplication tensor. Extend its finite hostile to all field sizes and dimensions. This makes the comparison cost unbounded even at a fixed residue characteristic, with the exact optimal cost and the named first lost digit.

Let \(q=p^f\), \(d\ge3\), and \(G=\operatorname{GL}_d(\mathbf F_q)\). Label points by one-dimensional subspaces and hyperplanes by covector lines. Over \(\mathbf Q_p\), transport pointwise multiplication from the named points to the named hyperplane basis using an equivariant linear isomorphism \(T\) fixing the unit. Define the guard of a rational array as the smallest nonnegative \(g\) for which \(p^g\) times every entry is in \(\mathbf Z_p\). Put \(v=(q^d-1)/(q-1)\), \(r=(q^{d-1}-1)/(q-1)\), \(\ell=(q^{d-2}-1)/(q-1)\), \(c=q^{d-2}\). Let \(N\) be the incidence matrix and \(J\) the all-ones matrix. The two pair orbits give every transfer in the form \(T=\delta N+(1-r\delta)J/v\), where \(\delta\ne0\). Write \(k=v_p(\delta)\). Then the exact guards are
\[
\begin{array}{c|l}
T &\max(0,-k)\\
T^{-1}&\max(0,f(d-2)+k)\\
T((T^{-1}u)\odot(T^{-1}w))&\max(0,f(d-1)+k,f(d-2)+2k).
\end{array}
\]
In particular an integral transfer needs at least \(f(d-1)\) product digits, and this is attained when \(\delta\) is a unit. The optimal maximum guard if transfer, inverse, and forward product are all charged is \(\lceil f(d-1)/2\rceil\). If both directional multiplication tables are charged, it is \(\lceil fd/2\rceil\). For the inverse use \(k'=-f(d-2)-k\). The lower bounds in these optimizations follow by averaging the opposing affine terms \(-k,f(d-1)+k\) and \(1\cdot f-k,f(d-1)+k\), respectively. For the upper bounds take an integer \(k\) nearest \(-f(d-1)/2\) or \(-f(d-2)/2\) respectively and substitute. At \(q=2,d=3\) the guards reduce to the Fano formulas; at \(q=2,d=4\) there are 15 sites, minimum integral-transfer product cost 3, and optimum joint cost 2.

## Exact denominators from rank-three intersections

The pair counts give \(NN^{\mathsf T}=cI+\ell J\); on augmentation \(T^{-1}=N^{\mathsf T}/(c\delta)\), whereas on the constant line the unit is fixed. In particular entry contrasts already give the two linear guards exactly. For a named hyperplane \(y\) write \(w_y=N^{\mathsf T}e_y-(r/v)\mathbf1\). Then \(T^{-1}e_y=\mathbf1/v+w_y/(c\delta)\). Write \(\operatorname{avg}(z)=\sum z_i/v\). Multiplying two of these columns and applying \(T\) gives integral constant and linear contributions and the two quadratic terms
\[
 \frac{\operatorname{avg}(w_y\odot w_z)}{c^2\delta^2}\,\mathbf1+
 \frac{N(w_y\odot w_z-\operatorname{avg}(w_y\odot w_z)\mathbf1)}{c^2\delta}.
\]
The average is \(-c/v^2\) for distinct hyperplanes and \(r q^{d-1}/v^2\) on the diagonal. For output hyperplane \(a\), the second numerator reads
\[
 I_{ayz}-(r/v)(I_{ay}+I_{az}+I_{yz})+2r^3/v^2 ,
\]
where \(I\) counts intersections. Put \(t=(q^{d-3}-1)/(q-1)\). Every pair count and each of \(r,v\) agree with \(\ell\) modulo \(q^{d-2}\). Hence the displayed numerator is congruent to \(I_{ayz}-\ell\bmod q^{d-2}\): it always contains \(q^{d-3}\), and after division by that factor it is \(-1\bmod p\) when the three covectors are independent and zero otherwise. (When \(d=3\), \(t=0\), and the same congruences still apply.) This proves the upper bound and the integral-transfer leading-digit rule. For sharpness, use \(y\ne z\) and contrast an output \(a\) dependent on \(y,z\) but distinct from them with an independent output. All terms except the triple counts cancel, leaving a difference of exactly \(q^{d-3}/(c^2\delta)\). This gives \(f(d-1)+k\) when positive. If \(k>f\), then \(f(d-2)+2k\) is strictly worse, and the distinct-input average term has uniquely lowest valuation. This also handles cancellation at the transition \(k=f\): the contrast still witnesses the tied bound.

## What transfers, and what does not

Class invariance cannot recover this budget. The named point and hyperplane permutation modules have the same rational character in every rank: their matrices are intertwined by \(N\), which is invertible over \(\mathbf Q_p\) because \(c\ne0\) and \(r\ne0\). Thus even cycle types agree, by testing powers of each element. An equivariant permutation identification would identify a point stabilizer's fixed hyperplane; none exists for \(d\ge3\). Indeed the subgroup fixing the point line acts fully on the quotient and by all shears into the point line. An invariant hyperplane containing the line would give a nontrivial proper invariant hyperplane of the quotient, and one not containing the line would be moved by a shear. This is the projective point/hyperplane construction in [Bosma–de Smit](https://www.math.ru.nl/~bosma/pubs/ANTS2002.pdf), with an extra local question about a multiplication table, not merely its rational character.

The [marked lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) separates agreement of projections from precision at a joint map. Here the first lost bit is determined by a three-covector rank test after the required re-indexing; the full cost grows with \(d\), although the residual test remains ternary in its *number of arguments*. The product is pointwise, equivalently multiplication on named diagonal matrices. Neither this calculation nor the source inversion transports full matrix multiplication, or constructs an absolute shtuka.
