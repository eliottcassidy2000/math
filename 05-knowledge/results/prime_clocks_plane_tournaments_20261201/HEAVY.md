# Eliminating singleton shifts on the prime-square clock

**PROVED.** Suppose $p+1$ unit speeds cover the primitive $p^2$-clock at strict threshold $1/(2p)$ with no full signed parent. Let $r$ be the number of occupied parents, $s$ the number represented by one speed each, and $h=r-s$ the number represented by at least two. If $h\ge2$, the number of distinct vectors of relative shifts of the $h$ heavy parents over **all** base times is at most
$$
                              r!/s! .
$$
In particular any two heavy parents have two-parent replacement price $H\le r!/s!$. Their observed relative shifts must lie in a finite algebraic set of bounded cardinality, even though the singleton shifts can vary. This gives an all-prime exclusion of four-parent exceptions below. It also implies $r\ge(1-o(1))\log p/\log\log p$ along any sequence of exceptional primes of increasing size.

## Recovering the finite set from the moments

A parent is the signed unit speed modulo $p$. In one primitive base-time fiber, parent $i$ contributes a translate $B_i+x_i$ of its fixed digit set $B_i\subset\mathbb F_p$, of size $d_i$. There are $p$ sites and $p+1$ tokens, so the tokens are all of $\mathbb F_p$ with a single repeated value $e$. Subtract the shift of the first heavy parent from every token and from $e$, so $x_1=0$. The other $h-1$ heavy shifts are the variables. Each singleton contributes a single value $z_j$. These additive coordinates and the simultaneous observation across parents are given in the [carry equations](SQUARE-MOMENTS.md). Repeated speeds are excluded by the inherited equality case for a $p$-speed cover.

Define polynomials $b_k(x)$ in those $h-1$ variables by
$$
   \sum_{k\ge0} b_k(x)T^k =
        \prod_{i\text{ heavy}}\ \prod_{\beta\in B_i}
                   (1-(x_i+\beta)T)^{-1}.
$$
Here $b_0=1$ and $\deg b_k\le k$. The product on all $p$ field elements is $1-T^{p-1}$. Since $r\le(p-1)/2<p-1$, the product on all tokens is $1-eT$ modulo $T^{r+1}$. Consequently
$$
  (1-eT)\sum_{k=0}^r b_k(x)T^k
       \equiv\prod_{j=1}^s(1-z_jT)\pmod {T^{r+1}} .
$$
In particular $b_k(x)=e b_{k-1}(x)$ for $s+1\le k\le r$. These are $h$ polynomial equations, of degrees at most $s+1,\ldots,r$, in $h-1$ heavy shifts and $e$.

**Why the projection to heavy shifts is finite.** Work over the algebraic closure of $\mathbb F_p$. The heavy shifts lie in the common zero locus of the two-by-two minors of the matrix with rows $(b_{k-1},b_k)$ for $s+1\le k\le r$. We show its projective closure has no points at infinity. At such a point, with homogeneous heavy coordinates $u_1=0,u_2,\ldots,u_h$ not all zero, the highest-degree parts of these minors must vanish. They are the corresponding minors formed with $c_k$, the coefficients of
$$
                   C(T)=\prod_{i\text{ heavy}}(1-u_iT)^{-d_i}.
$$
This follows termwise by scaling the variables, including when a highest-degree part cancels identically. The two columns therefore have a linear dependence. There are two possibilities.

* If $c_k=\lambda c_{k-1}$ for $s+1\le k\le r$, the truncation of $(1-\lambda T)C(T)$ to degree $r$ is a polynomial of degree at most $s$ with constant term one. Factor it into $s$ linear factors $1-w_jT$, padding by $w_j=0$ as needed. On multiplying through and taking a logarithmic derivative we obtain the power sums of a multiset with $d_i$ copies of each $u_i$ and one of each $w_j$. They equal $\lambda^k$ for $1\le k\le r$. The zeroth moment also agrees modulo $p$, since the total multiplicity is $p+1$. There are at most $h+s+1=r+1$ different nodes including $\lambda$. The Vandermonde equations in degrees zero through $r$ require the multiplicity at each node to agree with that of the single token at $\lambda$ modulo $p$. The only positive integer splits allowed are all $p+1$ together or groups of sizes $p$ and one. Every heavy parent must therefore have the same coordinate.
* Otherwise $c_s,\ldots,c_{r-1}$ are all zero. This is impossible at $s=0$ since $c_0=1$. For $s>0$, factor the truncation of $C(T)$ through degree $r-1$ into $s-1$ such factors, and multiply through as above. The heavy multiset with these $s-1$ extra nodes has all power sums zero through degree $r-1$ including the zeroth, since its total size is $p$. There are at most $r-1$ distinct nodes. Vandermonde forces every multiplicity to be divisible by $p$, hence all heavy parents again coincide.

In both cases $u_1=0$ forces every $u_i$ to vanish, contrary to having a projective point. A positive-dimensional affine algebraic set has projective closure meeting the hyperplane at infinity. Thus the minor locus is finite. This reasoning includes the case in which the repeated-site variable $e$ could escape to infinity while the minors still vanish.

It remains to bound the number of points seen. Each irreducible component of the $h$ equations in $(x,e)$ projects to a single heavy vector, since its image is irreducible and the possible vectors form a finite set. By the affine Bézout degree bound there are at most $\prod_{k=s+1}^r k=r!/s!$ components, including components of positive dimension. One way to see this version is to start with degree one for the ambient space. On each successive hypersurface, a component it contains retains its degree, and the sum of the degrees cut from any other component is at most the old degree times the hypersurface degree by projective Bézout. Discarding repeats only lowers the sum. This proves the asserted cardinality bound.

For two heavy parents the single minor $b_s b_{s+2}-b_{s+1}^2$ gives the sharper bound $H\le2s+2$. Its leading coefficient in the one relative shift, for the moving parent's count $d$, is
$$
 \binom{d+s-1}{s}^{\!2}\frac{(d+s)(1-d)}{(s+1)^2(s+2)}\ne0\pmod p .
$$
Indeed $2\le d\le p-1-s$ and $s+2=r<p$. This agrees with the two-heavy-parent inequality from [Pollard's theorem](BOUNDS.md).

## Prime bounds and four-parent exclusion

For two heavy parents of ratio $g$, it is important that $H$ is an observable of the clock that we can count before knowing any child digits. Normalize the first parent to 1. At base times $1\le y\le(p-1)/2$, its shift is zero, and the other shift is $-\operatorname{round}(gy/p)/(gy)$ in $\mathbb F_p$. Two values agree precisely when the ordinary rational numbers $\operatorname{round}(gy/p)/y$ agree: the cross determinant has absolute value at most $(y+y')/2<p$. These are exactly the directions $(y,[gy]_p)$ using centered residues, giving the quantity $h_g$ of the [two-parent theorem](SQUARE.md). In particular the eventual minimum $1+\lceil(p-1)/4\rceil$ bounds every heavy pair. It follows that $r!\ge p/4$ eventually if there are at least two heavy parents. If there is only one, the other $r-1$ speeds must cover one missing child, which [costs](SQUARE.md) asymptotically $p/(4\log p)$. The stated logarithmic lower bound on $r$ follows in both cases.

Here is a finite, effective height cutoff independent of that asymptotic. Put $m=(p-1)/2$ and let $d\ge2$ be the shortest nonzero sup norm in the determinant-$p$ slope lattice. Among its $m$ signed points in the centered half-square, each primitive direction has multiplicity at most $m/d$, hence $d\le H$. The shortest direction contributes at most $m/d$. Any other direction of height $d'$ has $2dd'\ge p$ by the nonzero determinant. Its multiplicity is at most $\lfloor 2md/p\rfloor\le d-1$. Thus $m\le m/d+(H-1)(d-1)$, or $m\le d(H-1)\le H(H-1)$.

**PROVED with finite-exact cases.** An exceptional cover for $p\ge7$ must have at least five occupied parents. One, two and three parents are excluded by the [repair and two-parent proof](SQUARE.md) and the [three-parent proof](SQUARE-MOMENTS.md). All support sizes are already settled for $7\le p\le61$. For larger primes a four-parent cover must have at least two heavy parents. Otherwise the three outsiders must repair a missing child using the initial half and the multiples of just two primes, by the replacement theorem. The upper half contains three consecutive integers starting at an odd integer, which are pairwise coprime.

With four parents, $H\le4!=24$, so the height cutoff gives $p\le1105$. The [exact slope census](four_height_replay.py) more conservatively checks every prime through 1153. The largest admitting any heavy pair with $H\le24$ is 89. At 89 its only possible signed ratios are $2$ and $44$, both having $H=23$. The remaining primes above 61 are $67,71,73,79,83,89$. The [four-parent carry tests](FOUR-REPLAY.md) exclude every support at those primes. This proves the four-parent exclusion for every prime. The all-support search also covers 67 and 71. The [five-parent Fourier bounds](FIVE-GRAM.md) reduce five parents to a finite range, and the [support census](FIVE-SUPPORT.md) and [child-count proof](FIVE-COUNTS.md) exclude that case too.

## Six parents

An exception on exactly six parents would require at least three repeated parents. With two repeated parents the [single-minor bound](HEAVY.md) gives $H\le10$, attained at no prime above 37 by the [height census](four_height_replay.py). With one repeated parent there are only five outsiders. For $m=(p-1)/2\ge36$ the upper half contains four consecutive odd integers whose first is prime to three, and a power of two. Those five numbers are pairwise coprime, so the initial segment and at least five prime divisors are needed in the replacement formula.
