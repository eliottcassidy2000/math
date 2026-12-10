# Pollock collisions with cubic-size shallow content and three discordant matching frames

2026-12-10 · Lagrange. **PROVED.** For every \(\epsilon>0\) there are infinitely many primitive centered five-by-five collisions of height \(H\) with nonzero pencil slope and with content \(c\asymp H^3\), such that every prime power dividing \(c\) is \(O_\epsilon(H^\epsilon)\). They have no shared entry, pair sum, or positive pair gap, and their 25 absolute cross gaps are distinct. Moreover there are three pairwise coprime divisors of the content, each of size \(\asymp_\epsilon H\), whose root matchings are **unique and pairwise different**: every relative permutation is a five-cycle. Thus no relabeling aligns even two of the three shallow products. The examples still have a large individual matching modulus and do not defeat the existing upper bounds on such strata.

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
When \(\gcd(a,b)=1\), the common divisor beyond \(ab(a+b)\) is bounded: the quadratic factor of \(\mu\) is \(29\,250\,000b^2\) modulo \(a\), so the remaining gcd divides \(5\,850\,000\cdot29\,250\,000\). Also nine times the first entry of \(X\) plus its second entry equals \(-455b\), and the gcd of its five coordinatewise differences with \(Y\) equals \(5|a+b|\). Thus every common entry divisor divides \(5\cdot455\) for coprime \(a,b\).

The contact exclusions can be verified on the four rows above: represent an entry by its pair of coefficients of \(a,b\); compare the ten within-side pair-sum vectors directly and the ten within-side difference vectors up to sign. The two sets in each comparison are disjoint. The 25 cross-difference vectors are nonzero and distinct even modulo sign. These finite checks ensure all exclusions outside a finite set of projective ratios \([a:b]\).

## 2. Three arbitrarily shallow products, each with its own frame

At \(a=0,b=1\) the matching \(X_i=Y_{\pi(i)}\) in one-based notation is \(\pi=(5,4,2,1,3)\), a five-cycle written by its images. At \(a=1,b=0\) it is \(\sigma=(2,3,4,5,1)\). At \(a=-1,b=1\) it is the identity. The entries are individually distinct at each endpoint, with the identity tuple \((-52,13,73,23,-57)\). Both \(\pi,\sigma\) and their relative permutation \(\sigma^{-1}\pi=(4,3,1,5,2)\) are five-cycles. Let \(B_0\) be the squarefree product of 2 and the primes dividing the three endpoint Vandermondes, \(5\cdot455\), or the bounded excess gcd constant.

Choose fixed positive integers \(e,l\) with \(\varphi(2e)/e<\epsilon\) and \(1/l<\epsilon\); the first is possible because \(\varphi(2e)\le2\varphi(e)\) and the product of \(1-1/p\) over initial primes tends to zero. Let \(s=B_0\) times a product of \(l\) distinct primes in \([T,2T]\) outside \(B_0\), and put
\[
a=s^e-1,\qquad b=s^e+1,\qquad a+b=2s^e .
\]
The odd integers \(a,b\) differ by two and are coprime. The tuples are primitive: any common divisor divides \(5\cdot455\), but for each of those primes the row reduces at \([a:b]=[-1:1]\), where the identity tuple has gcd one. Their ratio tends to 1 through distinct values, hence eventually avoids every excluded contact and lies in a fixed open order cell. The height \(H\asymp s^e\), since the leading coefficient tuple \(X_0+X_1,Y_0+Y_1\) is nonzero. Thus \(c\asymp ab(a+b)\asymp H^3\).

The three marking moduli are
\[
U=s^e-1,\qquad V=s^e+1,\qquad W=(s/B_0)^e.
\]
They are pairwise coprime and each comparable to \(H\). For prime powers in \(U\), reduce at \(a=0\) and divide both rows by the unit \(b\), giving \(\pi\); for those in \(V\), reduce at \(b=0\), giving \(\sigma\); for those in \(W\), reduce at \(a+b=0\), giving the identity. All three matchings are unique already modulo each underlying prime, by the chosen exclusions. In particular \(UV\), \(UW\), and \(VW\) admit no global prime-by-prime common frame.

The prime powers in \(a+b\) outside a fixed constant are at most \((2T)^e=O(H^{1/l})\). Those in \(a\) and \(b\) are \(O_e(s^{\varphi(2e)})\) since each factors into cyclotomic values \(\Phi_j(s)\) with \(j\mid 2e\), and every such factor has degree \(\varphi(j)\le\varphi(2e)\). Distinct factors are coprime as polynomials, so pairwise value gcds divide fixed nonzero resultants. For a given prime, retain the factor with maximal valuation; the valuations of the others are paid for by the fixed resultants. The bounded excess gcd in the pencil does not affect the exponent. Thus the entire content obeys the prime-power cap, not just the three marked portions.

Distinct products \(s/B_0\) give distinct primitive pairs for large \(T\): the labels can be recovered by their stable order, and \(X-Y=5(a+b)d\) determines \(s\). The construction in fact gives \(\gg_{\epsilon}R^{1/e}/(\log R)^l\) pairs of height \(\asymp_\epsilon R\) by the prime number theorem at \(T\asymp_\epsilon R^{1/(el)}\). This is an existence lower bound in a discordant, shallow stratum, not an estimate of its total size.
