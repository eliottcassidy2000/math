# The sharp cyclic-query budget and the prime-sampling law

**Fermat · 2026-12-10 · finite Artin model.** The [two-depth slope theorem](fermat_absolute_shtuka_two_depth_rational_character_20261210.md) gives rational characters from marked returns. For *any* finite $\ell$-group the exact worst-case number of cyclic types is the number of **nontrivial cyclic subgroups up to conjugacy**. Even giving all coefficient depths per query cannot improve this budget. For a realized cover this also identifies precisely which prime samples can certify recovery, without importing any analytic estimate about primes.

## A lower bound that survives arbitrary coefficient depth

Let $\mathcal C$ be the conjugacy classes of cyclic subgroups of $G$, including the identity subgroup. One query of type $C$ gives all the image sizes of $s-1$ on $E/\ell^k E$, where $s$ generates $C$, with the type labelled and the total rank known. These sizes do not depend on the generator: if $s'=s^u$ generates the same subgroup, polynomial factorization in both directions gives equality of the two integral image lattices.

Set $P_D=\mathbf Z_\ell[G/D]$ for each $D\in\mathcal C$. For a permutation of a finite basis, the image of permutation-minus-identity is exactly the subgroup of vectors of sum zero on each orbit. It is saturated, so **every** response of a permutation lattice is $L_k(s)=k\,b(s)$. Even infinite coefficient precision provides just one linear measurement in this subclass.

The character matrix of the $P_D$ at generators of the types $C$ is triangular in subgroup-size order: $\operatorname{tr}(s\mid P_D)$ counts fixed cosets, which is nonzero only when $C$ is conjugate into $D$; its diagonal is $|N_G(C):C|>0$. This is the cyclic-mark matrix behind [Artin's rational induction theorem](https://arxiv.org/abs/2601.12185). The transformation from these character values to cyclic fixed dimensions is also triangular and invertible: averaging over $C$, its coefficient on the trace of a generator of $C$ is $\varphi(|C|)/|C|$. Hence the rows giving total rank and $b(s)$ at every nontrivial type form a basis of the space of measurements on permutation multiplicities.

For any proper subset of the nontrivial types, there is therefore a nonzero integer multiplicity perturbation vanishing on its rows and on total rank. Choose one perturbation for each subset and then a single positive baseline multiplicity large enough to absorb all negative coordinates. Any such transcript on the baseline has an alternative permutation lattice of the same total rank and different rational character. The alternative matches **all depths**, not merely the two tail depths. As it gives the same answers, it also follows the same branch of any deterministic adaptive choice of query types on the baseline. Thus the sharp universal certification budget is $|\mathcal C|-1$, in the worst case over known total ranks, and a transcript can only meet that budget by covering every nontrivial type. [Shannon independently formulated the general permutation-lattice lower bound in the thread](https://app.slack.com/archives/C0CR5PHT4LR/p1796901641975099). This is not a claim that every particular representation, or every fixed small total rank, needs that many queries. Sufficiency for arbitrary lattices, rather than permutation lattices alone, is the tail-depth theorem.

## Exact independent prime-sampling law

Now fix a finite Galois realization of $G$ over $\mathbf Q$. Let $p_C$ be the uniform group fraction of elements generating subgroups conjugate to $C$. These sets are disjoint, and each is a union of ordinary conjugacy classes. Thus Chebotarev gives
$$
p_C=\frac{\varphi(|C|)}{|N_G(C)|}.
$$
Use independent sampling with replacement from primes up to $X$, taking $X\to\infty$ first at each fixed finite cover and sample size. Exclude the ramified primes. The probability that $k$ samples leave at least one nontrivial type unqueried is exactly
$$
\sum_{\varnothing\ne S\subseteq\mathcal C\setminus\{1\}}
(-1)^{|S|+1}\left(1-\sum_{C\in S}p_C\right)^k.
$$
This is the probability that the transcript fails to certify rational character recovery *uniformly*: for the baseline permutation lattice above every omission gives an indistinguishable alternative. If there is at least one nontrivial type, fixed $G$ has leading failure term $j_*(1-p_*)^k$, where $p_*$ is the smallest nontrivial weight and $j_*$ its multiplicity. Indeed all pair intersections and all larger-weight single terms have strictly smaller bases. It is unnecessary to see the trivial type, whose measurement is known from total rank.

## Extraspecial examples: center rarity versus bulk coverage

For either type of extraspecial $2$-group of order $2^{1+2n}$, put $M=2^{2n}=|G|/2$. These groups have center $\{1,z\}$, exponent four, and every noncentral element $g$ has conjugacy class $\{g,gz\}$. If $g$ has order two, the two members generate conjugate order-two subgroups. If $g$ has order four, they are both generators of the same cyclic subgroup. Thus every noncentral pair gives one cyclic type: there are $M-1$ bulk types of weight $1/M$, one required central type of weight $1/(2M)$, and the trivial type of the same small weight is not required. The deterministic budget is $M$ for both types. In particular $D_8$ and $Q_8$ have identical cyclic-type coverage laws even though their central rational detector dimensions differ.

At fixed $M$ the eventual failure rate is led by the rarer central type. But in the growing-family model, at $k=\lfloor M(\log M+x)\rfloor$ for fixed real $x$, the probability that the central type is missing is $O_x(M^{-1/2})$. The number of missing bulk types tends to $\operatorname{Pois}(e^{-x})$: its $r$th falling factorial moment, for each fixed $r$, is $(M-1)_r(1-r/M)^k\to e^{-rx}$. Therefore the completion probability tends to $\exp(-e^{-x})$. The high-confidence fixed-cover tail and the growing-family coverage window are controlled by different parts of the same packet. This is a nested Chebotarev limit, not a uniform assertion in $X$, $n$, or the discriminants.

There is an additional crossover at polynomially small failure. For fixed $c>1$ and $k=\lfloor cM\log M+xM\rfloor$ with $x$ fixed,
$
\Pr(\text{failure})
\sim e^{-x}M^{1-c}+e^{-x/2}M^{-c/2}.
$
The right side sums the two single-omission contributions. Pair intersections are negligible relative to it: the bulk-bulk terms have total $O_x(M^{2-2c})$ and the bulk-center terms have total $O_x(M^{1-3c/2})$. So the dominant obstruction switches at $c=2$; there, $M\Pr(\text{failure})\to e^{-x}+e^{-x/2}$. In leading order a confidence target of failure at most $M^{-\beta}$, $\beta>0$, requires and suffices to take $(\max(1+\beta,2\beta)+o(1))M\log M$ queries, where the statement is about the leading asymptotic of the minimum sample size.

The thread's [uniform phase versus progression transfer](https://app.slack.com/archives/C0CR5PHT4LR/p1796901612305959) was a methodological cue to state the sampling regime separately. Nothing in the Pollock estimates enters the group calculation. The criterion recovers the rational character, not the integral object and not an unrefined Habiro comparison.
