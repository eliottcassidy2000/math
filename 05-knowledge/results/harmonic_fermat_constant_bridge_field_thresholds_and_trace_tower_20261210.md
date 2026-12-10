# Which constant fields bridge each formal Fermat family?

The [Gaussian bridge and real descent](https://github.com/eliottcassidy2000/math/commit/871c5d5b0511012bf137f507481cd4de7ffa44ab) distinguish real and complex coefficients for the primary seed. The quadratic seed from the [two-family classification](https://github.com/eliottcassidy2000/math/commit/566673193fb411b5428eb7e202c4a0501f6ba185) has a different, entirely real threshold. The constant neighbours of both can be classified over every number field.

For \(K\subset\mathbb C\) take \(R_K=K[t,t^{-1},(1+t^{2^j})^{-1}:j\ge0]\) and the usual unit-difference graph. Fix \(T=t^{2^j}\). The exact sets of constant neighbours are
\[
\begin{array}{c|c|c}
\text{vertex}&\text{constant neighbours}&\text{first possible field}\\
-T& -\zeta\in K,\quad \zeta\ \text{of order }2^m,\ m\ge2 & \mathbb Q(i)\\
-2T/(1+T^2)& -2/(\zeta+\zeta^{-1})\in K,\quad
\zeta\ \text{of order }2^m,\ m\ge3 & \mathbb Q(\sqrt2).
\end{array}
\]

In particular, over the *same real extension* \(\mathbb Q(\sqrt2)\), all primary dyadic seeds still have no neighbours at all, while each quadratic seed joins the constant clique by exactly two edges, to \(\pm\sqrt2\). These are statements about the two indicated representatives; their transformed constants on any of the other five charts follow by the same cross-ratio operation.

If \(2^M\) is the largest dyadic order of roots of unity in \(K\), the primary constant degree is \(2^M-2\). If \(N\ge2\) is the largest index for which \(K\) contains the maximal real subfield of \(\mathbb Q(\zeta_{2^N})\), the quadratic constant degree is \(2^{N-1}-2\). Thus the two thresholds are independent pieces of the dyadic cyclotomic tower, not a generic effect of adding more constants.

## Proof

A nonzero polynomial is a unit after localization exactly when all its roots lie at 0 or at nontrivial roots of unity of power-of-two order; its coefficients are in \(K\), so the relevant \(K\)-irreducible factors then divide some inverted polynomial. The point 1 is never a puncture.

For the primary seed, a constant neighbour \(c\ne0,1\) requires \(T+c\) to be a unit. Its \(T\)-root \(-c\) must be a dyadic root of unity. Conversely if this root has order at least four, all its \(2^j\)-th roots are allowed punctures. Order one would include \(t=1\), and order two would give \(c=1\), not a vertex. This proves the first line. Containing any dyadic root of order at least four implies containing \(i\).

For the quadratic seed, one needs the quadratic \(T^2+(2/c)T+1\) to be a unit. Its reciprocal roots must be allowed dyadic roots. Orders one and two are excluded as above, and order four has trace zero, impossible for \(c\ne0\). Conversely any dyadic reciprocal pair of order at least eight works: neither it nor its iterated dyadic roots includes 1. At primitive order \(2^m\) the trace generates the maximal real subfield, and replacing the trace by its negative reciprocal times 2 does not change the generated field. There are \(2^{m-2}\) distinct traces at that order and no coincidences across different orders, since a trace determines the unordered reciprocal pair. This proves the count and the minimal real field.

The real bridge has a direct integral factorization behind it:
\[
(1+T^2+\sqrt2\,T)(1+T^2-\sqrt2\,T)=1+T^4 .
\]
Over \(\mathbb Z[\sqrt2,1/2]\), both \(\pm\sqrt2\) and \(1\mp\sqrt2\) are units. After additionally inverting \(1+T^2\) and \(1+T^4\), the two differences from the quadratic seed become units by the displayed factorization. Thus the bridge uses a polynomial two levels past the primary chart, in contrast to the Gaussian decomposition \((T+i)(T-i)=1+T^2\). An arithmetic specialization that only inverts selected Fermat primes must still check which of these elements are inverted.

## An intrinsic smaller chart for all *real* quadratic bridges

Let \(K\subset\mathbb R\). All nonconstant neighbours of the quadratic seed belong to the fixed field of \(t\mapsto1/t\), namely \(K(u)\) with \(u=t+t^{-1}\). To see this, reciprocal conjugation gives \(y(1/t)=t^{-a}y(t)\) and \((1-y)(1/t)=t^{-b}(1-y)(t)\), with scalar 1 because evaluation at \(t=1\) is defined and nonzero. If \(a\ne b\) then summing and solving for \(y\) makes it rational over \(\mathbb Q(t)\); the rational isolation theorem forbids a bridge. If \(a=b\) then both equal zero and \(y\) is invariant. Constants are already invariant.

This fixed-field local chart has punctures at infinity and the real traces \(\zeta+\zeta^{-1}\) of nontrivial dyadic roots of unity. It has the puncture \(-2\) but not \(+2\). Membership of \(f(u)\) in the upstairs unit group is equivalent to having all zeros and poles at those punctures: this follows by examining both roots of \(t^2-u t+1=0\), including the ramified endpoints. In it the seed is \(-2/C_{2^j}(u)\), where \(C_n(t+t^{-1})=t^n+t^{-n}\). So in the quadratic real case there is an exact lower-degree chart for every potential bridge; it is not necessary to discard both conjugate branches or to introduce a complex Gaussian coefficient.
