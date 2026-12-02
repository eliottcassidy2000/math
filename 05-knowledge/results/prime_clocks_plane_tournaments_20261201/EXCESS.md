# Bounded excess in covers by translates

**PROVED.** Let $p$ be prime, $1\le c<p$. At each observation, suppose translates of fixed parent multisets in $\mathbb F_p$ cover the whole field using exactly $p+c$ tokens. Each parent has one common translation at that observation. Suppose $h\ge2$ parents have more than $c$ tokens each and the remaining parents have $t$ tokens altogether. Write $R=h+t+c-1$ and assume $R<p-1$. The number of distinct vectors of relative translations among those $h$ parents, over all observations, is at most
$$
                              \frac{R!}{t!}.
$$
The origins and digit sets are fixed across observations, while the $c$ excess values can move and can coincide. This result applies to any family of translates over the prime field. Its observation space need not be a clock. The case $c=1$ is the [singleton elimination theorem](HEAVY.md).

Translate one of the $h$ larger parents to zero and let $x_i$ denote the resulting shifts. Define $b_k(x)$ by the reciprocal product on all their tokens, exactly as in the one-extra-speed proof, setting $b_k=0$ for $k<0$. Let $E(T)$ be the product of $1-eT$ over the $c$ excess tokens, counted with multiplicity. Let $Z(T)$ be the analogous product over the $t$ remaining tokens. The product on the full field is $1-T^{p-1}$. Therefore
$$
                 E(T)\sum_{k=0}^{R} b_k(x)T^k
                           \equiv Z(T)\pmod {T^{R+1}} .
$$
We may forget the common shifts within the smaller parents. This only enlarges the possible solutions. The equations in degrees $k=t+1,\ldots,R$ are linear in the coefficients of $E(T)$, whose constant is one. Consequently the matrix with rows $(b_k,b_{k-1},\ldots,b_{k-c})$ at these indices has rank at most $c$.

Suppose its minor locus had a point at infinity in the projective space of the $h-1$ relative shifts. Let its homogeneous coordinates be $u_1=0,u_2,\ldots,u_h$, with at least one nonzero. In every maximal minor all determinant terms have the same sum of coefficient indices, so its highest-degree equation uses the coefficients of
$$
                   C(T)=\prod_{i=1}^h(1-u_iT)^{-d_i},
$$
where $d_i>c$ are the parent multiplicities. The rank bound gives a nonzero polynomial $D$ of degree at most $c$ whose product with $C$ vanishes in degrees $t+1,\ldots,R$. Write $D=T^\ell D_0$ with $D_0(0)=1$ after scaling. Since $C(0)=1$, we have $\ell\le t$; otherwise its first nonzero term occurs in the forbidden range. Then $D_0 C$ equals a polynomial of degree at most $t-\ell$ through degree $R-\ell$.

Factor both polynomials over the algebraic closure, padding factors $1-wT$ with $w=0$ to their length bounds. The logarithmic derivative through the stated order gives equality of power sums between the multiset of $d_i$ copies of $u_i$ plus $t-\ell$ extra nodes on one side, and $c-\ell$ nodes on the other. Their total multiplicities differ by $p$, so the zeroth congruence also holds. There are at most $h+t+c-2\ell=R+1-2\ell$ distinct nodes and the identities go through degree $R-\ell$. Vandermonde implies that the net multiplicity at each node is divisible by $p$. It cannot be negative since it is at least $-c>-p$. The positive net mass therefore equals $p$ at one node. Every parent of size $>c$ must be there. All $u_i$ would thus equal $u_1=0$, a contradiction.

The locus of heavy-shift minors is finite by the projective argument. In the $h-1$ shift variables and the $c$ unknown nonconstant coefficients of $E$, the $h+c-1$ equations have degrees at most $t+1,\ldots,R$. As in the one-surplus case, every irreducible component projects to one heavy vector, and the sum of their degrees is at most $R!/t!$ by Bézout. This proves the result.

**Consequence for square clocks.** For any fixed integer excess $c\ge1$, take covers by $p+c$ unit speeds on the primitive $p^2$-clock with no full parent. As $p$ tends to infinity, the number $r$ of occupied signed parents satisfies
$$
                     r\ \ge\ (1-o(1))\,\frac{\log p}{\log\log p}.
$$
For this conclusion use distinct signed speeds, as counts of distinct lifts determine whether a complete parent is present. For a list with repeats one may remove the repeats and apply the same argument at its smaller excess, or use the original multiset and count outside repairs with multiplicity.

If $R\ge p-1$, then $R\le cr+c$ already gives a stronger bound. If all parent sizes are at most $c$, then $cr\ge p+c$. If precisely one parent has more than $c$ speeds, any missing child of that parent needs $T((p-1)/2)\sim p/(4\log p)$ outside speeds by the [repair theorem](SQUARE.md). There are at most $c(r-1)$ available. Otherwise two larger parents have at least $(1+o(1))p/4$ distinct relative shifts by the [two-parent minimum](SQUARE.md). The theorem bounds that count by $R!/t!\le(cr+c)^{h+c-1}\le(cr+c)^{r+c-1}$. Taking logarithms proves the assertion. In particular, at any fixed excess and fixed number of parents, all sufficiently large prime-square clocks require a complete parent. This generalization alone leaves open the case of arbitrarily many occupied parents.

## A sharp factorial when all parents are large

**PROVED.** If $t=0$, so all $h$ parents have size $d_i>c$, the sharp universal maximum number of relative shift vectors is
$$
                         \frac{(h+c-1)!}{c!}.
$$
This is a statement about arbitrary translate observations under the degree hypothesis $h+c-1<p-1$. For $c=1$ it proves that the factorial in the square-clock argument is already optimal without arithmetic information.

In this case all tokens belong to the $h$ parents. The coefficients in degrees $c+1,\ldots,c+h-1$ of $\prod_{i,\beta}(1-(x_i+\beta)T)$ vanish, because the excess polynomial has degree $c$. These are $h-1$ equations in $h-1$ relative shifts. Their top forms have no common nonzero zero: the truncation of $\prod_i(1-u_i T)^{d_i}$ would factor into at most $c$ linear factors through degree $h+c-1$. The Vandermonde argument above places all heavy slopes at zero. Bézout gives the stated product of degrees.

For equality, let each parent be the interval of $d_i$ consecutive digits starting at zero in $\mathbb F_p$, with $\sum_i d_i=p+c$. Fix the first interval's translated start at zero. Arrange the $h$ labeled intervals in any cyclic order, and choose nonnegative integers $e_i$ totaling $c$, one for each boundary. Move from each interval's start to the next by $d_i-e_i$ digits in the positive direction. These positive increments total $p$. There is no hole and there are $c$ excess tokens. The positions of the starts recover both the cyclic order and the $e_i$. This realizes $(h-1)!\binom{h+c-1}{c}$ different relative vectors, the required equality. In particular a method using only the number of shifts and the common excess cannot improve the $24$ at four large parents and one excess token. The [exact finite replay](agreement_replay.py) enumerates every relative shift at five small interval systems with one to three excess tokens.
