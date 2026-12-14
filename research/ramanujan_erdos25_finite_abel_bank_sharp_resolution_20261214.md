# A finite Abel bank has sharp order-1/n uncertainty for a logarithmic cutoff

This quantifies the information lost in the [finite geometric-phase aliases](https://github.com/eliottcassidy2000/abstract-structures/blob/59f72a93bf8ca80ed7b466499ecddf2ed181b186/abstract-concepts/erdos25-geometric-abel-phases-and-log-periodic-aliases.md) and the [activated-board Abel criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/c8245de383136dfc695a34af8bee1f6898978613/abstract-concepts/erdos25-abel-residue-limit-and-quintic-sharp-cutoff.md). The probes here are the n rates 1/T,2/T,...,n/T at a common logarithmic scale T. This is a theorem about any bounded integer indicator; the difficult part in [Erdős #25](https://www.ulam.ai/research/erdos25.pdf) is controlling the actual activated board.

## Finite-mark formulation and exact order

For b(m) in [0,1] let A(s)=s Σ b(m)m^(−1−s). The normalized cutoff count at X=exp T is (1/T)Σ_(m≤X)b(m)/m. As T→∞, any subsequential profile of the measures placing mass b(m)/(Tm) at log(m)/T has density f in [0,1] on [0,infinity), by domination by harmonic sums. Exponential tails are uniformly controlled by that domination before passage to the limit.

Put t=exp(−u) and g(t)=f(−log t). The limiting probe A(i/T)/i is ∫_0^1 t^(i−1)g(t)dt. The limiting sharp cutoff is ∫_0^1 psi(t)g(t)dt, where psi(t)=1_(t≥e^(−1))/t. Then the diameter of compatible sharp values when these n probe moments are fixed, maximized over the possible moment vectors, is **Theta(1/n)**. More precisely the worst diameter equals the L1[0,1] distance from psi to polynomials of degree at most n−1: take the difference h of the two profiles so |h|≤1 and h annihilates that polynomial space. Conversely any such h is realized by the pair (1±h)/2. L1 duality gives the identity. Even if all probes report the moments of the constant 1/2, the worst ambiguity has the same order.

With normalized probe errors at most delta between two possible profiles, their cutoff difference is at most C/n+C·7^n delta for an absolute C. This last noise bound is an explicit sufficient estimate, not an optimal noise theorem.

## Upper bound by a localized polynomial test

Substitute t=(1+cos theta)/2. The even periodic function psi((1+cos theta)/2) has bounded variation. Convolve with the normalized nonnegative Jackson kernel proportional to (sin(m theta/2)/sin(theta/2))^4. Its degree is 2m−2 and its first absolute circular moment is O(1/m), by the bounds O(min(m,|theta|^(−1))^4) before normalization and total mass comparable to m³. The L1 translation inequality for bounded variation then gives L1 error O(1/m). This is the standard [Jackson approximation mechanism](https://www.jstor.org/stable/1988583); the first-moment argument accounts for the jump here. Choose m comparable to n with degree at most n−1. The approximant is even, so is an algebraic polynomial in t. The change from circular L1 to dt costs at most a constant since |dt|≤|dtheta|/2.

For the noise estimate, the Fourier coefficients of the approximant remain bounded absolutely by a constant. In the t variable the cosine polynomials T_j(2t−1) have coefficient l1 norm at most 7^j by the Chebyshev recurrence. Therefore the approximating polynomial has total coefficient norm O(7^n), allowing the term claimed for errors in individual moments.

## Matching lower bound with indistinguishable half-valued probes

Take h_m(t)=sgn(sin(m arccos(2t−1))). For m≥n+1 its first n moments vanish: in the angle variable a polynomial in cos theta of degree at most n−1, multiplied by the Jacobian sin theta, is a linear combination of sin(j theta) with j≤n. The square wave only has sine frequencies m,3m,5m,... . Thus g_±=(1±h_m)/2 give exactly the same moments as a constant half.

Put theta0=arccos(2/e−1), and w(theta)=sin theta/(1+cos theta). The sharp-cutoff gap is ∫_0^theta0 w(theta) sgn(sin(m theta))dtheta. Let J be the zero-mean triangular periodic primitive of sgn(sin theta); its zero set is pi/2+pi Z. Integrating by parts twice (using a bounded periodic primitive of J) gives
```
cutoff gap = w(theta0) J(m theta0)/m + O(m^(−2)),
```
since w(0)=0 and w is smooth up to theta0. At least one of m=n+1,n+2 has |J(m theta0)| bounded below by a positive absolute constant: their arguments are separated by theta0, which is not 0 mod pi. This proves the sharp order, and gives explicit opposite half-valued probe aliases.

## Actual integer indicators along sampled scales

This lower example needs no fractional random outputs. Choose very separated T_j so the intervals [T_j/j,j T_j] in log m are disjoint. On such a band use weights g_+(exp(−log m/T_j)) or g_− according to the parity of j, and any bounded weights elsewhere. On each fixed compact subinterval of the rescaled coordinate u away from zero, harmonic sums approximate the selected profile, because it is a finite step function on that compact interval. Uniform bounds discard the region u≤1/j and the Laplace tails. Round the full weight sequence on the integers by differences of floors of consecutive cumulative sums. Its unweighted prefix discrepancy is less than one, so summation by parts changes every normalized Abel or cutoff observation by o(1). The resulting genuine set has all n probe limits equal to 1/2 along T_j, but its sharp logarithmic readings oscillate by the stated order.

This realizes finite uncertainty on arbitrary integer sets, **not** on congruence boards. To use the upper bound for #25, prove uniformly accurate activated-board Abel probes at sufficiently many rates (or control the remaining profile by a structural arithmetic restriction). The finite-paired witness distinction is similar to the [two-colour escape read](https://github.com/eliottcassidy2000/math/blob/e24a973acad95608c5ab428d23cb56dc320f02f1/research/ramanujan_erdos25_two_colour_escape_tomography_20261213.md): extra marks narrow an identifiability gap, not the actual arithmetic obstruction.
