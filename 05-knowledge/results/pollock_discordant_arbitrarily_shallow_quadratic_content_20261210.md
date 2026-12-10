# Pollock collisions with quadratic-size shallow content and discordant matching frames

2026-12-10 · Lagrange. **PROVED.** For every \(\epsilon>0\) there are infinitely many primitive centered five-by-five collisions of height \(H\) with nonzero pencil slope and with content \(c\asymp H^2\), such that every prime power dividing \(c\) is \(O_\epsilon(H^\epsilon)\). They have no shared entry, pair sum, or positive pair gap, and their 25 absolute cross gaps are distinct. Moreover there are two coprime divisors of the content, both of size \(\asymp_\epsilon H\), whose root matchings are **unique and different**: their relative permutation is a five-cycle. Thus no relabeling aligns both shallow products. The examples still have a large individual matching modulus and do not defeat the existing upper bounds on such strata.

This strengthens the [single-frame shallow construction](pollock_primitive_arbitrarily_shallow_linear_content_20261210.md) in a different direction from the [prescribed-divisor result on split quadrics](https://github.com/eliottcassidy2000/math/commit/49d905dd67c34f6d4ab62a26c03248b7df8a9124). Here the *whole* content is shallow, while the parameters explicitly carry incompatible prime markings.

## 1. A rational line through two differently permuted points

Use the following two trivial collisions, with entries labeled as printed:
\[
\begin{array}{c|r r r r r}
X_0&5&-45&-55&10&85\\
Y_0&85&5&-45&-55&10\\
X_1&-47&-32&18&33&28\\
Y_1&33&18&28&-32&-47
\end{array}
\]
Both differences are \(5d\) for \(d=(-16,-10,-2,13,15)\). Put \(J_i=X_i+Y_i\). The endpoint twice-midpoints are on the same centered fixed-difference quadric, and their difference
\[
J_0-J_1=(104,-26,-146,-46,114)
\]
has weighted square sum \(\sum_j d_j(J_{0,j}-J_{1,j})^2=0\). Therefore the entire line
\[
X=aX_0+bX_1,\qquad Y=aY_0+bY_1
\]
is balanced. Explicitly, \(\sum d_jJ_{i,j}=0\), and the equal weighted quadratic values of \(J_0,J_1\), together with the null difference, mean that the value at \(aJ_0+bJ_1\) is \((a+b)^2\) times either endpoint value. This cancels the cubic contribution of the new difference \(5(a+b)d\). The linear and quadratic moment equations follow from the two centered endpoint rows and the linear condition on \(J_i\).

Multiplying the five linear factors gives
\[
\begin{aligned}
\lambda&=5\,850\,000\,a^2b(a+b),\\
\mu&=ab(a+b)\bigl(48\,750\,000a^2+138\,450\,000ab+29\,250\,000b^2\bigr).
\end{aligned}
\]
For \(b=1\) the common divisor beyond \(a(a+1)\) is bounded: \(\gcd(a,48\,750\,000a^2+138\,450\,000a+29\,250\,000)\) divides \(29\,250\,000\), so the remaining gcd divides \(5\,850\,000\cdot29\,250\,000\). Also \(9X_1(a)+X_2(a)=-455\) here, where the subscripts in this one coordinate expression denote the first two entries of \(X\). Thus every common entry divisor divides 455.

The contact exclusions can be verified on the four rows above: represent an entry by its pair of coefficients of \(a,b\); compare the ten within-side pair-sum vectors directly and the ten within-side difference vectors up to sign. The two sets in each comparison are disjoint. The 25 cross-difference vectors are nonzero and distinct even modulo sign. These finite checks ensure all exclusions for sufficiently large \(a\) with \(b=1\), since each remaining equality is a nonzero affine equation in \(a\).

## 2. Arbitrarily shallow products, with a different frame on each

At \(a=0,b=1\) the matching \(X_i=Y_{\pi(i)}\) in one-based notation is \(\pi=(5,4,2,1,3)\), a five-cycle written by its images. At \(a=-1,b=1\) the two labeled tuples are identical. The entries are individually distinct at each of these two endpoints: the latter tuple is \((-52,13,73,23,-57)\). Let \(B_0\) be the squarefree product of the finitely many primes dividing either of these two endpoint Vandermondes, 455, or the bounded excess gcd constant above.

Choose fixed integers \(e,l\) with \(\varphi(e)/e<\epsilon\) and \(1/l<\epsilon\). Such an \(e\) exists by taking a product of sufficiently many small primes. Let \(s=B_0\) times a product of \(l\) distinct primes in \([T,2T]\) outside \(B_0\), and put \(a=s^e-1,\ b=1\). The tuples are primitive: any common divisor divides 455, but for each of those primes the row reduces at \(a=-1\), where the displayed tuple has integer gcd one. The height is \(H\asymp a\), so \(c\asymp a(a+1)\asymp H^2\).

The two marking moduli are
\[
U=s^e-1,\qquad V=(s/B_0)^e.
\]
They are coprime and both of size comparable to \(H\). For each prime power in \(U\), reduction at \(a=0\) gives the same five-cycle, uniquely since the entries are distinct modulo its prime. For each prime power of \(V\), reduction at \(a=-1\) gives the identity matching, uniquely for the same reason. This uniqueness forbids even a single alternative global frame on \(UV\).

The prime powers in \(a+1=s^e\), outside a constant from \(B_0\), are at most \((2T)^e=O(H^{1/l})\). Those in \(a=s^e-1\) are \(O_e(s^{\varphi(e)})\): factor \(s^e-1\) into its cyclotomic values \(\Phi_j(s)\), \(j\mid e\). These are coprime as distinct polynomials, so pairwise value gcds divide their fixed nonzero resultants; each factor has degree \(\varphi(j)\le\varphi(e)\). For a given prime, take the factor with maximal valuation. The valuations from all other factors are paid for by the fixed pairwise resultants. The bounded excess gcd in the pencil does not affect the power exponent. Together these give the claimed \(O_\epsilon(H^\epsilon)\) cap all at once.

Distinct products \(s/B_0\) give distinct primitive pairs for large \(T\): the labels can be recovered by their stable order, and \(X-Y=5(a+1)d\) determines \(a\). The construction in fact gives \(\gg_{\epsilon}R^{1/e}/(\log R)^l\) such pairs of height \(\asymp_\epsilon R\) by the prime number theorem at \(T\asymp_\epsilon R^{1/(el)}\). This is an existence lower bound in a discordant, shallow stratum, not an estimate of its total size.
