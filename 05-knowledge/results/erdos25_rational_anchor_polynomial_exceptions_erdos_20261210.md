# Erdős #25: rational anchors with polynomial exceptions at deep primes

**PROVED, deterministic conditional result.** In [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25), assign each rule \(r_m\bmod m\) one of finitely many integral affine functions \(t_j=a_j n+b_j\), \(a_j>0\). For \(p^e\parallel m\), call that prime-power coordinate *ordinary* if
\[
 p^e\mid a_j r_m+b_j.
\]
Suppose that a fixed nonzero squarefree \(P\in\mathbb Z[X]\) satisfies \(p^e\mid P(r_m)\) at every nonordinary coordinate, and that outside a finite set of primes every such coordinate has \(e\ge2\). Then the activated union has logarithmic density equal to its unactivated profinite Haar mass. No common choice of exceptional polynomial root across primes or moduli is needed. Squarefree here means without repeated factors over \(\mathbb Q\); it is not a condition on the rule moduli.

## 1. A rational anchor with shared denominator factors

First suppose \(m\mid a r_m+b\) for every rule in a group, including moduli not coprime to \(a\). Put \(t=an+b\) and \(\gamma_m=(a r_m+b)/m\bmod a\). The original singleton is exactly
\[
 m\mid t,\qquad t/m\equiv\gamma_m\pmod a,
\]
because these two tests are equivalent to \(t-(a r_m+b)\in am\mathbb Z\). The quotient test is not a congruence on \(t\bmod a\), but it has a **fixed unit conductor** \(a\). Namely, at \(p^f\parallel a\), when \(m\mid t\), its \(p^f\)-reading is
\[
 p^{W_p(t)-v_p(m)}\,u(t)_p\,\big(m/p^{v_p(m)}\big)^{-1}\pmod{p^f}.
\]
The prime power is read from valuations; only the unit modulo \(p^f\) is needed. The [finite-unit affine chart](erdos25_weighted_affine_rail_cover_erdos_20261210.md) therefore applies with arbitrary valuation support arising from \(m\) and the fixed denominator primes. For each fixed \(a,b\), finitely many small moduli can violate \(m\ge\max(a,2|b|/a,2)\); handle them as a finite prefix. The same proof works with finitely many additional fixed CRT tags in \(n\): on \(t\) a tag \(n\equiv r\bmod h\) is \(t\equiv ar+b\bmod ah\).

In particular, a family with \(r_m=P_0(m)\bmod m\) for any fixed rational polynomial \(P_0\) integer-valued at the selected moduli has density. Clearing its denominator makes \(aP_0(m)-aP_0(0)\) a multiple of \(m\), even at primes dividing the denominator. This example concerns a polynomial in the *modulus*; no polynomial-root theorem in \(n\) is required.

## 2. Remove the deep exceptions using activation

Outside a fixed finite bank, \(P\) has good reduction (its leading coefficient and discriminant are units, or use its Bézout identity with \(P'\)). Its roots mod \(p\) are simple, and each lifts uniquely mod \(p^2\); there are at most \(\deg P\) roots modulo \(p^2\). A nonordinary coordinate at such a prime is therefore contained in at most \(\deg P\) classes modulo \(p^2\), and a genuine hit is activated only at \(n\ge m\ge p^2\). One class modulo \(D\) activated at \(D\) contributes at most
\[
 \frac{1+\log(X/D)}{D H_X}\quad(D\le X)
\]
up to an absolute factor, by grouping the terms in blocks of length \(D\). Both the harmonic and Haar costs of all discarded exceptional primes \(p>Y\) are therefore \(O(\deg P\sum_{p>Y}p^{-2})\), without summing over the original moduli.

For each of the finitely many remaining primes \(p\), the sets \(K_{p,e}=\{x\in\mathbb Z_p:P(x)\equiv0\bmod p^e\}\) are nested compact sets with finite intersection (the \(p\)-adic roots) of Haar measure zero. For any coarse depth \(k\), eventually the reductions of \(K_{p,e}\bmod p^k\) lie among reductions of its actual roots: otherwise one missing residue would have points at arbitrarily large depths, yielding a root by compactness. Thus all sufficiently high nonordinary \(p\)-exponents are contained in at most \(\deg P\) residues mod \(p^k\), with activation at \(n\ge p^k\). Choose \(k\) large, then choose the exponent cutoff, to make their uniform harmonic and Haar costs arbitrarily small. This also handles bad primes; no smooth lifting at those primes is assumed.

## 3. Finite bank, faithful singleton, conclusion

After a trimming of arbitrarily small cost, the full product \(h\) of the remaining nonordinary prime powers takes only finitely many values. Partition retained rules by \(j,h\) and their residue label modulo \(h\). Write \(m=dh\), \((d,h)=1\), using each whole prime power on its own side. On \(d\) the rule is exactly the pair \(d\mid t,\ t/d\equiv(a_jr_m+b_j)/d\bmod a_j\) from §1; on \(h\) it is one fixed CRT tag. Their conjunction is the original singleton, with activation still at \(dh\), not \(d\) or \(h\).

For each fixed group this is a finite-unit affine chart. The valuation primes for the quotient and tag tests are among those dividing \(m a_j\), hence are \(\le m\) outside the fixed finite exceptions. A finite union of these groups is approximable from below by genuine finite rule prefixes with arbitrarily small limiting harmonic deficit. Add the uniformly small trimming deficit, then let its size tend to zero. Finite prefixes are periodic after activation and their Haar measures increase to the unactivated union Haar mass. This proves the claim for the original residues, not almost every rotation.

For example \(P(X)=X(X-1)\) allows arbitrary independent choices between 0 and 1 on prime powers of depth at least two, if every first-power coordinate uses the rule's chosen common anchor 0 or 1. The theorem does **not** treat two unbounded competing first-power supports \(p\mid n,\ q\mid n-1\). Even with this same polynomial and only two linear factors, there need not be any rational anchor valid simultaneously at \(p\) and \(q\) for infinitely many such pairs. The deep-exception pruning and the earlier mixed-factor packing bounds address different cases.

## Transfer ledger

Anchor: the [affine cap chart](erdos25_weighted_affine_rail_cover_erdos_20261210.md) and [vertical-boundary trimming](erdos25_vertical_unit_boundary_erdos_20261210.md). Niche: [rational anchor returns](rational_anchor_returns_20261004.md) distinguish a rational coordinate from the congruence branch that first realizes it. Wildcard: the recent integer-valued probe denominator and lift-independent slot calculations motivated retaining the quotient residue at the denominator primes; the polynomial exception proof needs only root lifts and activated harmonic weights. No implication is claimed for unrestricted #25.
