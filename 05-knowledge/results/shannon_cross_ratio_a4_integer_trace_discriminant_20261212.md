# The A4 code has a uniform discriminant law for every integer cross-ratio trace

Extend [Euclid's conductor-seven globalization](https://app.slack.com/archives/C0CR5PHT4LR/p1797050794013259) and [Parmenides's discriminant computation](https://app.slack.com/archives/C0CR5PHT4LR/p1797050842376489). Take *any* integer trace $S$, and let $K$ be the cyclic cubic with equation
$$
f_S(\lambda)=\lambda^3-S\lambda^2+(S-3)\lambda+1=0.
$$
If $E$ is the splitting field of the associated labelled self-dual code and $L$ is any of its quartic subfields, then
$$
\operatorname{Gal}(E/\mathbb Q)=A_4,\qquad
\Delta_L=2^6\Delta_K,\qquad
\Delta_E=2^{18}\Delta_K^4.
$$
In particular the new ramification is always at two, at exactly the same strength; no odd prime becomes newly ramified. These are number fields carrying finite code charts, not global arithmetic shtukas.

## Equations and integral index

The cubic is a [simplest cubic](https://doi.org/10.1017/S0027763000007741) with the sign-changed parameter. It is irreducible for integer $S$: its only possible rational roots are $\pm1$, and neither can vanish. Its other roots are the two cyclic transforms, so $K$ is real cyclic cubic. Both $\lambda$ and $1-\lambda$ are units by evaluating the monic polynomial at 0 and 1.

Write $u_i=-\lambda_i$, so $\prod u_i=1$. The three conjugates change by the cyclic packet action. They have two negative signs and one positive sign at every real place, since each real anharmonic orbit of length three meets the three intervals separated by 0 and 1. Thus none of the conjugate unit classes is a square in the totally real field $K$. Their product is a square; the classes are distinct and span rank two. They are the same pair of Kummer generators as in the labelled code: $-g(\lambda)=-1/(1-\lambda)$ and $-g^2(\lambda)=(1-\lambda)/\lambda$. Consequently adjoining their square roots gives the minimal field over $K$, with group $V_4$, and the cyclic action on those classes gives $A_4$ over $\mathbb Q$.

Choose $s_i^2=u_i$ with $\prod s_i=1$. The four signed sums with an even number of minus signs have polynomial
$$
Q_S(X)=X^4+2S X^2-8X+S^2-4S+12 .
$$
They are distinct, since a coincidence would identify two squares $u_i$. All are nonreal (the two imaginary square roots have different absolute values), so $\Delta_L$ is positive. Comparing the six differences gives $\operatorname{disc}(Q_S)=2^{12}\operatorname{disc}(f_S)$. Thus the exact index in either quartic order is
$$
[\mathcal O_L:\mathbb Z[X\bmod Q_S]]=8[\mathcal O_K:\mathbb Z[\lambda]],
$$
once the field discriminants below are substituted.

## Exact local comparison

At every odd prime the Kummer units add no relative ramification: reduction of a unit is either a square and Hensel lifts it, or it becomes a square over the unramified quadratic. If an odd prime is ramified in $K$, the local cubic is totally ramified and cyclic. In $E$ the inertia group still has order three; possible unramified Kummer degree two would give a subgroup of order six in $A_4$, which is impossible. So the decomposition group is also order three, acting on the four roots with orbit sizes 3 and 1. The quartic's local factors are a copy of the local cubic and a rational factor, giving the same odd discriminant exponents even at a wild cubic prime. At odd primes unramified in $K$ there is no discriminant on either side.

At two, $f_S\bmod2$ is one of the two irreducible cubics, so $K_2$ is the unramified cubic, and $1,\lambda,\lambda^2$ are an integral basis there. The only possible square-root residue of $-\lambda$ is $\lambda^4\bmod2$. Any two lifts with the same residue have squares agreeing mod 4. Reducing $\lambda^8+\lambda$ modulo $4$ gives, for $S=0,1,2,3\bmod4$ respectively,
$$
2+2\lambda,\quad 2,\quad 2\lambda^2,\quad 2\lambda+2\lambda^2 .
$$
None vanishes. This four-entry unit test holds for the entire integer-trace family. A unit nonsquare modulo 4 generates a quadratic extension of discriminant exponent 2 over the unramified cubic: the square-root power basis has discriminant $4u$, and an index divisible by 2 would supply an integral half-vector whose norm makes $u$ a square mod 4. The other two quadratic characters have the same conductor by local Frobenius, which cycles the classes. Thus the inertia and relative group at two are $V_4$, and conductor–discriminant gives relative exponent 6. Its norm is $2^{18}$. In the quartic, the extension above it to $E$ has unramified degree three (its subgroup of order three does not meet inertia), so the quartic exponent is 6. The tower formula proves both displayed global discriminants.

For $S=-12$ this recovers $\Delta_L=2^6\cdot7^2=3136$ and gives quartic order index $216$ for the signed-sum generator. The local unit test is independent of whether the chart at 3 is the pointed supersingular one or an ordinary branch.
