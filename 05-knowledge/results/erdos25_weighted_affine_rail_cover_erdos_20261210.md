# Erdős #25: countably many weighted affine families

**PROVED, deterministic sufficient condition.** Activated singleton rules can be grouped on countably many affine functions \(t=a_j n+b_j\). Each group may use arbitrary valuation tests on \(t\), with all its unit tests read at one fixed conductor \(Q_j\). If the sum of the valuation-envelope masses weighted by \(a_j\) is finite, the original activated union has logarithmic density equal to its profinite Haar mass. The original residue choices are used; there is no rotation average. This can hold even if the vertical boundary in the original coordinates has positive measure and the sum of reciprocal moduli diverges.

## Hypotheses

Use [the activated convention of #25](https://conjectures.io/problems/erdos25-erdos-25) with modulus \(m\) active at \(n\ge m\). Partition the rules into groups indexed by \(j\), and optionally a set of rules whose reciprocals sum. In group \(j\) assume \(a_j\ge1\), \(b_j\in\mathbb Z\), and each \(m\ge\max(2,a_j,2|b_j|/a_j)\). Assume the following exact representation: for \(n\ge m\), the hit \(n\bmod m=r_m\) is equivalent to

    f_(j,m)(W(t),u(t) mod Q_j)=1,    t=a_j n+b_j,
    W_p(t)=v_p(t),                   u(t)_p=t/p^v_p(t).

Each \(f_{j,m}\) is a Borel indicator using valuation coordinates only at primes \(\le m\); there is no bound on the number of such primes or their valuation depths. Unit reduction modulo the fixed \(Q_j\) is independent of \(m\). Let \(V_j\) be the valuation projection of the union of these tests: the set of \(W\) for which some rule succeeds at some unit phase. This is Borel because the unit quotient is finite. The sufficient budget is

    Σ_j a_j ν(V_j) < ∞,

where \(\nu\) is the independent geometric valuation law.

An immediate example is \(m\mid a_j n+b_j\) with \(\gcd(a_j,m)=1\): \(Q_j=1\), and \(V_j\) is the event that at least one modulus in group \(j\) divides the profinite \(t\). One can also use \(m=de\) with \(\gcd(d,e)=\gcd(d,a_j)=1\), require \(d\mid t\) and prescribe any residue \(n\bmod e\), where \(e\) ranges over a fixed finite set within the group. In \(t\) the latter condition is a congruence modulo \(a_je\), so a fixed \(Q_j\) suffices. All its valuation primes are \(\le m\) under the size assumption.

## Proof

Write \(F_j=\bigvee_m f_{j,m}\), \(F_{j,K}=\bigvee_{m\le K}f_{j,m}\). Use the [unit-quotient cap lemma](erdos25_vertical_unit_boundary_erdos_20261210.md): any bounded test in one finite unit quotient with arbitrary Borel valuation coefficients has cap average tending to its Haar-geometric mean, at every fixed phase. For every valuation-only Borel set \(V\), the cap average additionally satisfies the uniform all-cutoff bound \(M_Y1_V\le C\nu(V)\) by the cap probability bound.

For a hit at \(n\le X\) in group \(j\) we have \(a_j n/2\le t\le3a_j n/2\), and \(a_j\le X\). Take \(Y=\lceil3a_jX/2\rceil\), so \(H_Y/H_X\) is bounded by an absolute constant. The map \(n\mapsto t\) is injective; harmonic weights obey \(1/n\le3a_j/(2t)\). When one drops the restriction \(t\equiv b_j\bmod a_j\), this gives an upper bound, not an equality. With the cap sampling \(t\le Y\), every tested valuation at primes \(\le m\) is exact because \(m\le X\le Y\). Thus any activated hit in group \(j\) implies \(W\in V_j\) in the cap model, even with its independent auxiliary valuations above \(Y\). The entire group therefore costs at most \(C' a_j\nu(V_j)\) in normalized harmonic weight, uniformly in \(X\). If there are no active rules the bound is automatic.

For each fixed group, an activated hit with no hit from its prefix \(m\le K\), at \(n\ge K\), implies \(F_j-F_{j,K}=1\) in the cap model once \(X\ge K\). In fact the active witness uses exact valuations, and *every* prefix rule is mature, so its test is exact too. By the same comparison of weights and the finite unit-quotient cap lemma, the limsup of this residual harmonic weight is at most \(C'a_j\int (F_j-F_{j,K})\). This tends to zero as \(K\to\infty\). No conditional independence between two different affine functions, and no uniform bound on the conductors \(Q_j\), is used.

Now discard groups beyond a finite bank by the summable \(a_j\nu(V_j)\) bound; each group in the bank is approximated from below by a finite rule prefix with arbitrarily small limiting harmonic deficit. The optional exceptions are approximable in the same way by the activated one-class estimate \(O(1/m)\) in normalized harmonic weight, uniformly in \(X\). Hence the full union is approximable from below by finite subunions with arbitrarily small limsup deficit. The densities of finite subunions are their profinite Haar masses and increase to that of the full union. This proves the theorem.

## Hostile example in the original coordinates

Partition odd primes into sets \(B_j\), \(j\ge1\), each having divergent reciprocal sum. Put \(L_j=2^{j+2}\); for each \(p\in B_j\) use one modulus \(L_jp\) with residue \(-j\bmod L_jp\). Moduli are distinct, all size constraints hold, and \(t=n+j\) is the group function. The group envelope in \(t\) has mass \(1/L_j\): conditioned on \(L_j\mid t\), at least one prime in \(B_j\) divides \(t\) almost surely. Thus the weighted budget converges while even each individual group's sum of reciprocal moduli diverges.

The original-coordinate vertical boundary has positive measure. For almost every original \(W\) with \(W_2=0\), every \(B_j\) has infinitely many primes where \(W_p=0\), including after ignoring \(p\mid j\). Any finite neighborhood in the unit group admits a compatible odd \(j\) (choose \(-j\) to match its prescribed 2-adic digits), then a fresh such prime \(p\) in \(B_j\). One can extend that neighborhood to a hit modulo \(L_jp\) without changing any prescribed coordinate. So the fiber is dense. On the other hand every rule is contained in one of the 2-adic gates \(n\equiv-j\bmod 2^{j+2}\) for odd \(j\), whose conditional total mass is at most \(\sum_{j\ {\rm odd}}2^{-j-1}=1/3\). Thus this is neither a summable-reciprocal case nor a null vertical boundary case in the original coordinate system.

## Transfer ledger and open branch

Anchor: the arbitrary-valuation finite-unit cap lemma. Niche: [rational affine transfer on tournament clocks](prime_clocks_plane_tournaments_20261201/DEEP.md) distinguishes a change of readout from a new sampling law. Here the new sampling law is paid for by a one-sided harmonic factor \(a_j\); it is not an equality. Wildcard: the competing solid-number affine functions and the fixed step palette in the #158 packet reduction suggested grouping witnesses before budgeting the loss. No cross-function independence is asserted. In particular this proof does not treat a single modulus assembled from large, independently assigned prime-power pieces on several competing affine functions. That mixed-factor case and unrestricted #25 remain open.
