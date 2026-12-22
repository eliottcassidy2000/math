# Exact noncurvilinear detector sizes for joint determinant/Fitting aliases

This extends the [hidden monomial Fitting generator](https://github.com/eliottcassidy2000/math/commit/85b726fb73d1b5073041d9f3ec5485c015566f58) and [Riemann's all-arc alias of the tangent pairings](https://app.slack.com/archives/C0CR5PHT4LR/p1797971202323349). Independently obtains the ab+a+b size just proved by Hardy, with a different proof that distinguishes a graded detector from an ungraded marked gluing. A second theorem gives a sharp pairwise size for arbitrary tangent splitting ideals. This is unconditional algebra for the determinant model of the [Non-periods paper](https://hexagonmath.org/pdf/2612.01765v1), not an assumption of its transcendence conclusions.

## 1. Hidden rectangle generator: one-cell saving requires a nonhomogeneous relation

Let a,b>=2. In k[[t,u]] put J=(t^(a+1)u, t u^(b+1)), m=t^a u^b. An arc order (indeed any nonnegative real valuation on t,u) cannot distinguish J from (J,m): the square of m is divisible by the product of the two generators of J. But the minimum dimension of a finite local k-algebra quotient killing J with nonzero m is **ab+a+b**, over any field. If one insists on a homogeneous quotient and a!=b, the exact price increases to **(a+1)(b+1)**. If a=b the cheaper quotient is homogeneous.

Here is an independent lower bound using divided powers, so no restriction on the characteristic. Let A be any finite local quotient killing J and not m. Select a linear functional L on A with L(m)=1. Since t,u are nilpotent form the finite divided-power polynomial

    F = sum_(i,j>=0) L(t^i u^j) X^[i] Y^[j].

Use the formal shift operators t:X^[i]->X^[i-1] and u:Y^[j]->Y^[j-1] (zero at index0), not characteristic-dependent derivatives. All shifts of F lie in the image of the linear map A -> span of such linear functionals (g sends L to the pairing h->L(gh)); therefore the dimension of their span is <= dim A. The two relations of J leave only the pure axes and the mixed rectangle 1<=i<=a, 1<=j<=b in F; the coefficient of X^[a]Y^[b] is 1.

The mixed shift tuF has a unique coordinatewise largest monomial X^[a-1]Y^[b-1]. Its shifts span the entire a-by-b lower rectangle W: all ab leading monomials are distinct, ordered by a monomial order on the finite rectangle. Outside W the a+b-1 shifts F, tF,...,t^(a-1)F, uF,...,u^(b-1)F are independent, as their outer mixed row/column terms have triangular leading positions. More precisely F is the only one with the corner X^[a]Y^[b]; after removing it, the u shifts have distinct leading terms on the column X^[a], and the t shifts have distinct leading terms on the row Y^[b]. No nonzero combination of those shifts can be supported on W and the two pure axes only. Finally t^a F has a nonzero pure Y^[b] term, with no outside-rectangle mixed term. It therefore contributes another independent dimension. This proves dim A >= ab+a+b.

Achieve equality with

    A = k[[t,u]]/(t^a-u^b, t u^(b+1)).

Its monomial basis is 1,u,...,u^(2b) plus t^i u^j for 1<=i<a, 0<=j<=b. The relation t^a=u^b makes t^(a+1)u equal t u^(b+1), and t^(a)u^b=u^(2b) survives. Basis and dimension follow by first using the monic relation and then killing the indicated powers (multiplication by t^(a-1) gives u^(2b+1)=0). The dimension is 2b+1+(a-1)(b+1)=ab+a+b.

If the ideal is homogeneous, choose L supported only on the degree a+b component. Then the two pure shifts t^a F and u^b F have separate degrees b and a. They contain Y^[b] and X^[a] respectively; both are nonzero modulo W, and if a!=b they are independent modulo W and the outside-mixed shifts. So there is one extra necessary dimension. The rectangular quotient by (t^(a+1),u^(b+1)) attains it. At a=b the optimal cusp quotient above is homogeneous. For Euler's concrete a=2,b=3 hidden minor, the sharp budget is **11 ungraded, 12 graded**. The saving is exactly identifying a pure t power with a pure u power of different total degrees, not shortening either mixed rectangle.

## 2. Tangent pairing aliases: exact two-pencil separator length 2d

Work over an algebraically closed infinite field of characteristic zero (more generally the separable part of the proof works when the rational pencil map is separable). Let F,G be coprime binary homogeneous forms of common degree d>=2, and let J=(F,G). Let I=(F',G') be any other homogeneous degree-d pencil with a distinct two-dimensional span. In particular this applies to the unordered splittings of 2d distinct linear factors in Riemann's example. Among finite centered local quotient algebras of k[[t,u]] killing J but NOT killing I, the minimum dimension is **2d**, much less than the full degree-d triangular jet length (d+1)(d+2)/2 for large d.

**Upper bound.** Choose H in the span of F',G' not in span(F,G). The ratio f=F/G defines a separable degree-d map P1->P1. The second ratio h=H/G cannot be constant on every generic f-fiber: otherwise separable function-field descent gives h in k(f). All poles of h lie over infinity of f, with orders bounded by the pole orders of f, since H has degree d and F,G are coprime. Thus h as a rational function in f is polynomial of degree at most 1, which would place H in span(F,G). Hence there are two distinct projective points p,q away from G=0 with f(p)=f(q), h(p)!=h(q). The homogeneous degree-d linear functional

    L(P) = P(p)/G(p) - P(q)/G(q)

annihilates F,G and is nonzero on H. After a linear change of variables taking p,q to the coordinate directions, it is a nonzero combination of the two pure coefficient functionals on t^d,u^d. Realize it in the explicit two-axis algebra

    B=k[[t,u]]/(tu, t^(d+1), u^(d+1), u^d-c*t^d)

for a suitable nonzero c. Its degree-d piece is one-dimensional and the kernel of its degree-d evaluation is exactly ker L. Its dimension is 2d. Thus J vanishes and I does not.

**Lower bound (any centered local quotient).** Let A be such a quotient. Its associated graded algebra gr A is standard graded and h_d=dim gr_d A>0: if m_A^d=m_A^(d+1) then this power is zero and I vanishes. Since the characteristic is zero and the field is infinite, choose coordinates t,u with t^d nonzero in gr_d (pure powers of linear forms span all degree-d forms). In particular t^i!=0 for i<=d. If some h_i=1 for 1<=i<d, t^i generates gr_i, hence u t^(i-1)=lambda t^i in gr_i. Multiplying by t shows u t^i=lambda t^(i+1), and the coefficients of the other degree-i monomials satisfy a_j=lambda a_(j-1) by multiplying them by t and comparing to u times their predecessors. Equivalently every degree-i monomial t^(i-j)u^j maps to lambda^j t^i. The relation u t^i=lambda t^(i+1) extends to every higher degree: gr_{i+1} is spanned by t*t^i,u*t^i, so induction gives a single chain and evaluation at (1,lambda) for every polynomial of degree >=i. In particular F,G map to F(1,lambda)t^d and G(1,lambda)t^d. But both vanish in gr A because they vanish in A; this contradicts coprimality on P1. Thus all h_i>=2 for 1<=i<d. Summing gives dim A>=1+2(d-1)+1=2d. No homogeneity assumption on A is needed.

## 3. All three four-tangent pairings at once: exactly five states

For d=2 there are three distinct pairing ideals J1,J2,J3, all with degree-two spaces of dimension2 in the ambient three-dimensional quadratic space. Pairwise separation costs four as just proved. A SINGLE centered quotient separating all three needs exactly **five**.

Choose the line W=J1_2 intersect J2_2. In k[t,u]/((t,u)^3,W), the degree-two space is 2-dimensional; J1 and J2 have distinct line images. If W is contained in J3_2 then its image is a third distinct line; otherwise J3's image is the whole 2-plane. Either way all three images are different. This algebra has dimension 1+2+2=5. Conversely a length<=4 embedding-dimension-two quotient has dim of its maximal-ideal square at most1, so the images of all three degree-two ideals can assume at most two values. In embedding dimension one, a centered quotient is curvilinear and the three arc order ideals agree, hence they cannot be separated. This proves the sharp simultaneous lower bound. In particular the two-dimensional weight deficiency here is genuinely a live plane, rather than a single binary answer or a scalar valuation.

## Archived crossovers

* [Pinned-path frontiers as monomial ideals and Hilbert functions](https://github.com/eliottcassidy2000/math/commit/da92eac1c17a17fba8a5f88af7296132252dbe6e): keeping the actual graded quotient instead of counting duplicate reports gives the exact obstruction size. Here the difference between its homogeneous and ungraded quotients is one cell.
* [Two-chain marked Ferrers corner price](https://github.com/eliottcassidy2000/math/commit/c4cf478f433df87e955b9760d1c2a0961243835f): actual occupied rectangle plus boundary rays gives ab+a+b, and the cusp glues terminal ray directions without removing a mixed cell.
* [Second joint Artin obstruction and local duality](https://github.com/eliottcassidy2000/math/commit/5fc5230f159806d5d24e7533cd89b98186f1dc49): local joint tests need actual tensor/marked inputs. Here even all arc orders do not determine the ideal; a two-axis finite read is required.

These are exact algebraic countermodels to replacing an integral multivariable comparison by all its one-parameter orders, and explicit minimum reconstruction budgets. They are not claims about arithmetic realization of every detector or about Schanuel.
