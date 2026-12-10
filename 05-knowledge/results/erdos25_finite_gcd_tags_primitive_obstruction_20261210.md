# Primitive families obstruct every bounded exact-gcd tag budget

**Status:** an obstruction to making the [unpaid-gcd sufficient condition](https://github.com/eliottcassidy2000/math/commit/6794a215d8d52d28976007a5bdfea0717fdad35f) universal. It is **not** a counterexample to Erdős #25. In fact the constructed family has a natural density by a different, elementary bound.

For any $\epsilon>0$ there exists an infinite primitive set $\mathcal N$ of moduli (no distinct two comparable by divisibility) with $\sum_{n\in\mathcal N}1/n=\infty$. Use the zero residue class for each modulus and activate it at the modulus. The union has natural density less than $\epsilon$. Nevertheless, for **every** fixed $K$ and every assignment of at most $K$ gcd tags per rule, unpaid pair charge is arbitrarily large on finite subfamilies of reciprocal mass at most one. It can also be superquadratic along subfamilies with reciprocal mass tending to infinity.

## Bounded tags buy only bounded charge on a dyadic block

For any $F\subset[X,2X)$ and any rule $n\in F$, each tag $d\mid n$ covers ordered charge at most
$$
\frac1n\sum_{m\in F,\ d\mid m}\frac d m
\le \frac1n\left(1+\frac d X\right)
\le\frac3n.
$$
A paid pair must have its exact gcd in both tag lists, so the sum of its ordered charges is at most $3K\mu(F)$ where $\mu(F)=\sum_{n\in F}1/n$. This holds even if the lists are optimized **after** seeing the whole block.

For fixed $M,c\ge1$ with $c>1$, take the block
$$
F_N=\{cm:N\le m<2N,\ m\equiv1\bmod M\}.
$$
Write $S_d=\sum_{N\le m<2N,\,m\equiv1\bmod M,\,d\mid m}1/m$. If $(d,M)=1$ and $d\le N/(2M)$, CRT gives one progression of step $Md$ with at least $N/(2Md)$ terms in the interval, hence $S_d\ge1/(4Md)$. The gcd identity $\gcd(m,m')=\sum_{d\mid\gcd(m,m')}\varphi(d)$ gives
$$
\sum_{n,n'\in F_N}\frac{\gcd(n,n')}{nn'}
=\frac1c\sum_{d\ge1}\varphi(d)S_d^2
\ge\frac{1}{16cM^2}
 \sum_{\substack{d\le N/(2M)\\(d,M)=1}}\frac{\varphi(d)}{d^2}.
$$
For fixed $c,M$ this grows without bound, already by restricting to primes not dividing $M$. All pairs are compatible and share the factor $c>1$. Removing the diagonal costs only $\mu(F_N)\le1/c$; removing paid pairs costs at most $3K\mu(F_N)$ in ordered charge. Thus allowing a bounded number of exact tags cannot make this block's unpaid charge bounded.

## Assemble a primitive sequence with a small actual union

At stage $j$, let $M$ be the lcm of all previous finite groups. Choose a prime $c_j$ larger than all previously used moduli, with reciprocal less than $\epsilon/2^{j+2}$. Choose $N$ so large that the displayed ordered gcd charge of $F_N$ exceeds $j^4$. Include that whole block. No old modulus divides a new one, since all its $m$ are coprime to $M$ and $c_j$ shares no factor with $M$; no new modulus divides an old smaller one. Within the block no modulus divides another because they lie in one half-open dyadic interval.

Next choose another prime $d_j$ larger than every modulus so far, again with reciprocal less than $\epsilon/2^{j+2}$. Include finitely many moduli $d_jp$ with distinct primes $p>d_j$, stopping as soon as their reciprocal sum reaches 1. This is possible by divergence of reciprocal primes, and overshoot is less than 1. This second group preserves primitivity, since its two primes exceed all earlier moduli, and it ensures divergent total reciprocal mass.

Every member of a given group is a multiple of its core $c_j$ or $d_j$. Hence all positive hits from the late groups have upper natural density at most the sum of the reciprocals of their cores, by the elementary bound $\lfloor X/c\rfloor\le X/c$. The tail bound tends to zero, and every finite group prefix has a natural density (periodic up to finite activation differences). This proves existence and the bound less than $\epsilon$ without estimating any pair covariance.

For any fixed $K$, the single high-charge group at stage $j$ has unordered unpaid charge at least $(j^4-(1+3K)\mu(F_N))/2$, yet mass at most one. For a version with increasing mass, adjoin the first $j$ mass-supplying groups to it. The mass is between $j$ and $2j+1$, and the high-charge group's unpaid pairs still contribute the same lower bound. Thus the obstruction is not just about the formulation at small mass.

**Limitation on the method:** exact pair charge can greatly overprice a group of events sharing a rare core, even after removing all literal divisibility redundancy. A universal extension needs to exploit the cost of the *union* of such groups, as in the [divisor-envelope route](https://github.com/eliottcassidy2000/math/commit/37ad7bc1ccc89bc8a30f9adfe2a0812a3f748452), or use more than uniformly bounded exact tags.

## The obstruction need not have finitely many shift origins

There is also a version beyond the [finite-common-origin theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1796941889864959). At stage $j$, require both core primes to exceed $2j+1$, and in each group choose one residue modulo its own core missing all residues of the integers in $[-j,j]$. Use the integer representative of that residue as the common shift in that **one** group. Within any high-charge block all pairs are still compatible, so the unpaid-charge proof is unchanged, and primitivity depends only on the moduli. No finite set of integer origins can now cover the rules in all groups: in late groups each candidate origin fails already modulo the core. The summable-core bound still proves natural density, because activation at the original modulus implies activation at the core, and an activated shifted core contributes at most $X/c+1\le2X/c$ when $c\le X$ and zero otherwise. Choose the core reciprocal budget half as large to retain density less than $\epsilon$. Even deletion of finitely many common origins cannot remove the late bad blocks.
