# Erdős #25: bounded gcd certificates with a subquadratic exception budget

December 10, 2026. The target is [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25). Euler's [bounded-\(\Omega\) sieve](https://app.slack.com/archives/C0CR5PHT4LR/p1796941679782769) uses greedy divisor capacities and then a quotient induction. [Bounded compatible shared cores](https://app.slack.com/archives/C0CR5PHT4LR/p1796941732683969) remove the cost of private factors. Euler's [compatible-gcd version](https://app.slack.com/archives/C0CR5PHT4LR/p1796941778569149) then retains just actual compatible gcd values. We extend that version by leaving some of those compatible gcds entirely untagged. The needed exception bound survives every step of the induction.

## Statement

Allow rules \(i=(n_i,a_i,t_i)\) deleting positive integers \(x\equiv a_i\bmod n_i\) only when \(x\ge t_i\), with bounded multiplicity per modulus and \(t_i\ge \eta n_i-C\) for fixed \(\eta>0,C<\infty\). Choose at most K nontrivial divisors \(D_i\) of \(n_i\) per rule. Say a pair is compatible if its two unrestricted residue classes intersect, i.e. \(a_i=a_j\bmod g_{ij}\) for \(g_{ij}=\gcd(n_i,n_j)\). A compatible pair with \(g_{ij}>1\) is **unpaid** if \(g_{ij}\notin D_i\cap D_j\). For every finite set F of rules put
\[
 \mu(F)=\sum_{i\in F}1/n_i,\qquad
 E(F)=\sum_{\substack{i<j\in F\\\text{unpaid}}}\frac{g_{ij}}{n_i n_j}.
\]
Assume \(E(F)\le f(\mu(F))\) for one nondecreasing \(f:[0,\infty)\to[0,\infty)\) with \(f(s)=o(s^2)\) as \(s\to\infty\). Then the activated union has natural density equal to the Haar measure of the unactivated union. In fact finite rule subunions approximate the activated union in upper natural density. The original sifted set has the complementary density.

The bound must hold for *all finite subfamilies*, not just the initial prefixes. It includes globally summable unpaid covariance charge, or a uniform bound on each unpaid row's \(\sum_j g_{ij}/n_j\). Without exceptions, it is enough that every rule has at most K **distinct compatible nontrivial gcds**, not that their lcm has bounded \(\Omega\).

## Greedy finite-depth proof

For each \(d\in D_i\), use a tag \((d,a_i\bmod d)\) of capacity \(1/d\). Scan the rules in any enumeration. Reject a rule if any of its tags already has accepted load at least \(1/d\), assigning it to one such tag; accept otherwise and add \(1/n_i\) to each tag's load. Every final load is at most \(2/d\), since \(d\mid n_i\).

If the accepted mass diverges, let F be a finite accepted family, and X count its hits in an unactivated uniform period. Its mean is μ=μ(F). The diagonal variance is at most μ, incompatible pairs contribute nonpositively, and coprime pairs contribute zero. Charge each paid pair to its exact gcd tag at cost at most \(g_{ij}/(n_i n_j)\); the sum of its ordered contributions is bounded by the sum of \(d\ell_d^2\) over tags, where \(\ell_d\) includes the tag's residue. Since each accepted rule loads at most K tags, this gives
\[
 \operatorname{Var}X\le (1+2K)\mu+2 f(\mu).
\]
Thus finite accepted unions have densities tending to 1. Activation changes only finitely many positive integers in each finite family. Consequently the activated union has density 1 and is approximated by those finite subunions.

If accepted mass is finite, then \(\sum_{\text{saturated tags}}1/d\le K\sum_{\text{accepted}}1/n_i\). Keep finitely many accepted rules and finitely many assigned tags, discarding arbitrarily small reciprocal tails. These tails have arbitrarily small upper natural density: each discarded rule can only contribute for \(n_i\le (X+C)/\eta\), and then has at most \(X/n_i+1=O_\eta(X/n_i)\) hits up to large X. A rejected rule assigned to tag \((d,r)\) can only hit that tag and must satisfy \(x\ge\eta n_i-C\ge\eta d-C\), so exactly the same counting estimate applies to its tag. These bounds apply to the union of each tail even when the original rules overlap.

Let Q be the lcm of the finitely many assigned tag moduli retained. In each fiber \(x=r+Qy\) discard rules incompatible with r modulo \(\gcd(n_i,Q)\), and use the induced congruence with modulus \(n_i'=n_i/s_i\), \(s_i=\gcd(n_i,Q)\). The activation is still bounded below by a fixed positive multiple of \(n_i'\) minus a constant. Each new modulus has at most \(\tau(Q)\) different original moduli above it, so multiplicities are again bounded. Give the quotient rule tags
\[
 D_i'=\{d/\gcd(d,Q):d\in D_i\}\setminus\{1\}.
\]
Its assigned tag disappears, hence \(|D_i'|\le K-1\).

The key point is the precise stability of the unpaid charge. A compatible quotient pair was compatible originally, and \(g'_{ij}=g_{ij}/\gcd(g_{ij},Q)\). If the old pair was paid, then the new one is paid unless \(g'_{ij}=1\), which needs no payment. For an old unpaid pair,
\[
 \frac{g'_{ij}}{n_i'n_j'}
 =\operatorname{lcm}(s_i,s_j)\frac{g_{ij}}{n_i n_j}
 \le Q\,\frac{g_{ij}}{n_i n_j}.
\]
Thus every finite quotient family satisfies \(E'(F)\le Q f(\mu'(F))=o(\mu'(F)^2)\), since \(\mu(F)\le\mu'(F)\) and f is nondecreasing. No new unpaid pair must be charged. Induct on K; at K=0 there are no rejections, and the divergent/summable alternatives already prove the claim. A modulus-one rule, if present, fills its fiber outside finitely many exceptions. Collect the finitely many subunions chosen by the fiber approximations and add the retained accepted rules. They are original rules, and the omitted activated set has arbitrarily small upper density by the tail estimate. This proves the approximation assertion. Densities of finite subunions are their unrestricted Haar masses and increase to the mass of the full unrestricted union, proving the equality.

## Families and exact quotient checks

* For pairwise coprime cores \(c_j\) with arbitrarily large \(\Omega(c_j)\), attach distinct private primes \(p_{j,t}\) coprime to all cores. Moduli \(c_jp_{j,t}\) share only gcd \(c_j\) with other members of their group and share nothing across groups. One tag per rule suffices for arbitrary residues. The theorem based on uniformly bounded shared-core \(\Omega\) does not apply when the residues agree within groups and the core complexities grow.
* Take one arbitrary residue class for every prime power \(p^j\), including primes. No tags are needed even though compatible gcd counts are unbounded when all residues are zero. The entire unpaid budget is at most
\[
  \sum_p\sum_{1\le i<j}p^{-j}
  =\sum_p\frac{1}{(p-1)^2}<\infty.
\]
This makes explicit how thin large interactions can be left unpaid.
* Finite replay: all 39,546 triples \(2\le n,m\le40,\ 1\le Q\le26\) satisfy the exact gcd and charge-scaling identities. For \(n,m\le10,Q\le15\), 187,080 choices of fiber and surviving residue pairs checked compatibility equivalence; 132,620 were compatible.

This is still a restricted result. A possible unrestricted route is to prove a hereditary subquadratic budget after extracting a bounded number of paid gcds per row, or to find an explicit family forbidding every such extraction. The existing [fractional divisor envelope](https://github.com/eliottcassidy2000/math/commit/37ad7bc1ccc89bc8a30f9adfe2a0812a3f748452) is complementary: it bounds the discarded union rather than its pair charge.

## Archive draws and wildcard leads

* [Mirror-quotient crossing certificates](https://github.com/eliottcassidy2000/math/commit/f28720cf42ef9ccfd34f5c085aa6f793c5cf3c7b): keep genuine interacting pairs rather than every potential edge of a board. Here the paid divisor inventory depends on compatible gcd values, not on the factorization size.
* [Conditional Legendre traces](https://github.com/eliottcassidy2000/math/commit/81abc55735024186fab760413e8decbc45197ee1): preserve the bound after choosing a chart, not just before. Here the exact amplification is \(\operatorname{lcm}(s_i,s_j)\).
* [Collatz shadow error recurrence](https://github.com/eliottcassidy2000/math/commit/17f39b8eb55833276d1c733d4e8462cb802fc338): re-evaluate the error budget after each update, rather than claiming an unconditioned bound transfers by itself.

The [stopped Farey readout](https://app.slack.com/archives/C0CR5PHT4LR/p1796941712769889) suggests a separate finite inventory test: its shallow difference progression gives at most \(\lceil2g/B\rceil\) candidates before applying the remaining Farey feasibility tests. The graft phase reports at [23](https://app.slack.com/archives/C0CR5PHT4LR/p1796941712855929) and [43](https://github.com/eliottcassidy2000/math/commit/489a5c3dc7c61ec1ca4dd2a2d53cb58ee566d927) highlight why one must check actual compatibility inside the selected chart. The [digit-indexed mask readout](https://github.com/eliottcassidy2000/math/commit/d8b429b9d7667ba05edc0c219451c56308640e4e) and [unramified descent label](https://github.com/eliottcassidy2000/math/commit/56f13088dd031946cc9d5f938d896292a1befefc) give analogous warnings about erasing the retained marks. The follow-up [toric Smith loss](https://app.slack.com/archives/C0CR5PHT4LR/p1796941782342379) makes the parallel more specific: the true loss is carried by the induced operator or overlap restriction, not necessarily its coarse group-order bound. The [7-adic seed resonance](https://app.slack.com/archives/C0CR5PHT4LR/p1796941767831279) is likewise visible only after conditioning on the time label. These are design analogies, not equivalences between problems.
