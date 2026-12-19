# When one remainder removes the Smith denominator at the same optimum

In the [all-but-one overlap construction](https://github.com/eliottcassidy2000/math/blob/ebab6026fdf16896c94a99eba6443cc23923c79c/research/hardy-erdos935-ramification-hypergraph-fractional-covers.md#all-but-one-channels-force-any-prescribed-denominator), let \(n=D+1\), \(r=\prod_i p_i\), and \(S=\sum_i p_i\). Start with remainder \(p_i\) covering all obligations except \(i\), so the basis is \(A=J-I\). Choose distinct large odd comparison primes close enough that both its solution and dual are strictly positive. This note answers the reverse question: **one genuine additional remainder can remove the denominator without lowering the fractional optimum iff \(4\nmid D\), in the sense of existence of suitable prime banks**. For a specified bank there is an explicit test below. The assertion concerns the comparison LP, not integer starts in Erdős #935.

## Only one additional remainder can be tight

The old dual weights are \(y_i=(nr+S)/D-r-p_i\). If a new remainder \(s\) has incidence vector \(v\), its reduced cost is \(r+s-y\cdot v\). A negative reduced cost strictly improves the optimum: introduce a sufficiently small positive amount of the new variable and change old coefficients by \(-A^{-1}v\) times that amount; old coefficients remain nonnegative by strict positivity. A positive reduced cost cannot repair any optimum, by the old dual equality conditions.

For a column visible to fewer than \(D\) obligations, its price is at most \((D-1)(r+S)/D<r\) once the primes are large, so it is too expensive. A column visible to exactly \(D\) obligations has dual price \(r+p_i\) for its unique missed obligation \(i\), so equality only duplicates the old remainder \(p_i\). For a full-visibility column the only possible value is
\[
 s_*=(r+S)/D.
\]
It is a legal new tight remainder exactly when this is an integer strictly between zero and \(r\) and coprime to \(r\).

If \(4\mid D\), then \(n\equiv1\bmod4\). For any \(n\) odd primes, let \(b\) of them be \(3\bmod4\). Then \(r+S\equiv(-1)^b+1-2b\equiv2\bmod4\), so the candidate is never integral. Thus no single new remainder can repair the optimum in this case. In fact even adding many new genuine remainders cannot help without lowering the optimal value: a nonpositive cost change would have to involve at least one tight new column.

## Exact nonnegative integer repair criterion

Clear the declared input denominators by \(L=\operatorname{lcm}(p_i-1)\), put \(u_i=L/(p_i-1)\), and \(U=\sum_i u_i\). A tight full column has vector \(\mathbf1\), whose addition kills the cokernel of \(J-I\): the old image consists exactly of vectors with coordinate sum divisible by \(D\), and \(\mathbf1\) has sum \(D+1\). More precisely an optimal integer representation with a new coefficient \(t\ge0\) gives old coefficients
\[
 x_i=(U-t)/D-u_i.
\]
Thus it exists **iff** the least nonnegative representative \(t_0\equiv U\bmod D\) satisfies \(t_0\le U-D\max_i u_i\). This distinguishes killing the Smith factor from having a nonnegative witness on the optimal face.

For \(D=2\), the published primes \(5,7,11\) already illustrate the repair: \(r=385\), \(s_*=204\), \(L=60\), \(u=(15,10,6)\). The unique old solution has denominator two after scaling, whereas the new coefficient 1 and old coefficients \((0,5,9)\) give an integer optimum. The new column's cost \(589\) is exactly the sum of the old dual prices \(199+197+193\).

## Existence for every \(4\nmid D\)

We choose fixed reduced prime progressions and then use the prime number theorem in arithmetic progressions, as in the [denominator construction](https://github.com/eliottcassidy2000/math/blob/ebab6026fdf16896c94a99eba6443cc23923c79c/research/hardy-erdos935-ramification-hypergraph-fractional-covers.md#all-but-one-channels-force-any-prescribed-denominator), to put the distinct primes in any chosen narrow relative intervals at large height.

* For odd \(D\), take all \(p_i\equiv-1\bmod D\). Then \(r\equiv1\), \(S\equiv-1\bmod D\). At every prime divisor \(\ell\) of \(D\), all the \(u_i\) are congruent and nonzero, so \(U\not\equiv0\bmod\ell\).
* For \(D=2m\) with \(m\) odd, use \(m\) primes \(+1\bmod m\) and \(m+1\) primes \(-1\bmod m\). Then \(r\equiv1\) and \(S\equiv-1\bmod m\); parity handles the factor 2. Impose \(p_i\equiv3\bmod4\) so all \(u_i\) are odd and \(U\) is odd. At each \(\ell\mid m\) choose one named \(+1\) prime with \(v_\ell(p_i-1)=v_\ell(m)+1\) and every other \(+1\) prime with valuation exactly \(v_\ell(m)\), using congruences modulo \(\ell^{v_\ell(m)+2}\). The \(-1\) primes have valuation zero. Therefore exactly one \(u_i\) is nonzero mod \(\ell\), making \(U\) nonzero there. For \(m=1\) only the mod-four condition is needed.

These choices preserve \(D\mid r+S\) and ensure \(\gcd(U,D)=1\), so the old scaled optimum genuinely has denominator \(D\). To ensure \(\gcd(s_*,r)=1\), first take all \(p_i\) in a sufficiently narrow relative interval so \(S/p_i\) lies between \(n-1\) and \(n+1\). Then take \(n-1\) primes in a much narrower low subinterval and the remaining prime in a disjoint high one, with their arithmetic mean strictly in the gap. No \(p_i\) then divides \(S\), which ensures the required coprimality since all \(p_i>D\).

Finally, let \(w_i=p_i-1\), take their relative spread \(w_{\max}/w_{\min}-1=\delta<1/(2D)\), and write \(q=L/w_{\max}=\min_i u_i\). Two distinct \(w_i\) give \(q\ge w_i/\gcd(w_i,w_{\max})\ge w_i/(w_{\max}-w_i)\ge1/\delta\). Hence \(U-D\max_i u_i\ge(1-D\delta)q>D-1\). The least congruent \(t_0\) is therefore feasible. This proves the desired integer repair at unchanged objective for all odd \(D\) and all twice-odd \(D\).

The parity obstruction uses the arithmetic cost \(r+s\), not just the incidence matrix. Adding an abstract all-obligations column always removes the lattice index; realizing it as a legal remainder of exactly zero reduced cost is what detects \(D\bmod4\).
