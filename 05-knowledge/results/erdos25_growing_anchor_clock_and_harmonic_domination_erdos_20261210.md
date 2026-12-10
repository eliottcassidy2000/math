# Erdős #25: growing clock changes and countably many residue anchors

**Proved, restricted results.** Arbitrary congruence rules can be retimed by an unbounded additive amount \(o(\sqrt{\log\log q})\) without changing the activated union except on a set of logarithmic density zero. More generally, large clock changes are controlled by the number of residue anchors needed to describe the hits between the two clocks. Separately, countably many anchored families have the expected logarithmic density when their individual periodic footprints are summable. These extend the [bounded-clock and finite-affine results](erdos25_affine_anchor_clock_stability_erdos_20261210.md); they do not settle [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

Write a rule as \(n\equiv a_q\pmod q\), with one rule per distinct modulus \(q\). Its clock \(\tau_q\) activates it at \(n\ge\tau_q\); \(U_\tau\) is the resulting union in the positive integers. Write \(H_X(S)=\sum_{n\le X,\ n\in S}1/n\) and \(H_X=H_X(\mathbb N)\). A *straddled hit* at \(n\) matches its rule and lies between the two clock thresholds, including the smaller threshold and excluding the larger. An integer \(e\) is an anchor for this hit when \(n\equiv e\pmod q\); it suffices to supply a covering palette for the straddled hits, not for every rule.

## 1. Push each differing hit down to a primitive basis

Suppose both clocks lie in \([q/R,Rq]\), with \(R\ge1\) fixed. For each \(X\) let a finite set \(E_X\) of \(K(X)\) integer anchors cover all straddled hits at \(1\le n\le X\). Then, writing \(L(x)=\sqrt{1+\log\log(3x)}\),
\[
H_X(U_\tau\mathbin{\triangle}U_\sigma)
\ll (R+2\log R) K(X)\frac{\log(3RX)}{L(RX)}.
\tag{1}
\]
The implicit constant is absolute. In particular \(K(X)=o(\sqrt{\log\log X})\) suffices for logarithmic equivalence even with multiplicative retiming. A separate variable-delay version is
\[
H_X(U_\tau\mathbin{\triangle}U_\sigma)
\ll K(X)(1+\log R_X)\frac{\log(3X)}{L(X)}
\tag{2}
\]
if both clocks are at least \(q\), and both are at most \(R_Xq\) for every modulus \(q\le X\). Thus \(R_X\) may grow, with the displayed bound rather than a bounded-ratio assumption.

**Proof.** For any integer \(e\), put \(Q_e=\{q:a_q\equiv e\pmod q\}\), and let \(P_e\) be the elements of \(Q_e\) minimal under divisibility. Fix \(n\) in the symmetric difference. Some rule witnesses this and has an anchor \(e\in E_X\); call its modulus \(q\). Choose \(d\in P_e\) dividing \(q\), by taking a smallest divisor of \(q\) in \(Q_e\). Then \(n\equiv e\equiv a_d\pmod d\). If \(n\ge \max(\sigma_d,\tau_d)\), this one smaller rule would put \(n\) in both unions. Hence under the first hypothesis
\[
d/R\le q/R\le n< Rd,\qquad d\le RX.
\]
Under the delayed-only hypothesis \(d\le q\le n<R_Xd\), so \(d\le X\). The smaller rule need not itself straddle at \(n\). This is why the bound uses a primitive basis, not a chain-height bound for the original witnessing moduli.

For a fixed \(d\) and \(e\), the reciprocal sum of \(n\equiv e\bmod d\) in \([d/R,Rd]\) is at most \((R+2\log R)/d\), by charging the first term and bounding the rest by the integral for a decreasing function on the grid of spacing \(d\). On \([d,R_Xd]\) the corresponding bound is \((1+\log R_X)/d\). Summing over \(d\) in the indicated primitive bases and applying the uniform [Behrend reciprocal-sum bound](https://www.renyi.hu/~p_erdos/1967-09.pdf) proves (1) and (2). Neither sum needs independence between different anchors.

For the additive conclusion, let one clock be \(q\) and the other satisfy \(|\tau_q-q|\le T(q)\), with \(T\) nondecreasing and \(T(x)=o(\sqrt{\log\log x})\). Apart from finitely many moduli both clocks lie in \([q/2,2q]\); the exceptional moduli give only a bounded contribution from hits between their finite clocks. A straddled hit can use \(e=n-q\), which satisfies \(|e|\le T(2X)\). Thus the normalized upper bound is \(O((1+T(2X))/L(X))\). In particular the lower and upper logarithmic densities of the union or its complement are unchanged separately, even if the density is not known to exist. The primitive reciprocal-sum bound has the sharp finite order; this does not assert that the retiming threshold itself is sharp.

## 2. Euler-product domination, with and without a finite mask

For \(Y\ge2\), take independent nonnegative \(V_p\) for primes \(p\le Y\) with \(\Pr(V_p=k)=(1-1/p)p^{-k}\), and put \(N=\prod_{p\le Y}p^{V_p}\) and \(Z_Y=\prod_{p\le Y}(1-1/p)^{-1}\). Then
\[
\Pr(N=m)=\frac1{Z_Ym}\quad\text{for \(Y\)-smooth \(m\)},\qquad
\Pr(N\le Y)=H_Y/Z_Y.
\]
Every finite Boolean formula in divisibilities by moduli \(\le Y\) has under this law exactly its periodic Haar probability \(\mu(F)\): the valuation tails are \(p^{-k}\), and the primes are independent as under CRT. Therefore
\[
H_Y(F)\le Z_Y\mu(F).
\tag{3}
\]
For an increasing divisibility event, such as a union of sets of multiples, one has the better normalized inequality
\[
H_Y(F)\le H_Y\mu(F).
\tag{4}
\]
Indeed \(N\le Y\) is decreasing in the independent coordinates, so conditioning on it cannot increase the probability of an increasing event. The product correlation inequality follows by induction on the coordinates, starting from the covariance identity with an independent copy of a single coordinate. Equation (3) applies also to a union after deleting a finite periodic prefix; that masked event need not be increasing. Mertens gives \(Z_Y=O(H_Y)\) uniformly.

For completeness the same product model gives a direct order bound for the primitive sum used in §1. Write \(V_p=I_pJ_p(1+V'_p)\), where \(V'_p\) is an independent copy of the geometric exponent and \(I_p,J_p\) are independent Bernoulli variables of parameters \(2/p,1/2\), respectively. Conditional on the \(I_p,V'_p\), the exponents are a uniform Boolean cube on the \(I_p=1\) primes. Inclusion implies divisibility, so a primitive set meets that cube in an antichain. Sperner bounds the conditional probability by \(O((1+\sum I_p)^{-1/2})\). Since \(\mathbb E\sum I_p=2\log\log Y+O(1)\) and \(\operatorname{Var}\sum I_p\le\mathbb E\sum I_p\), splitting at half the mean gives \(O(1/L(Y))\) after averaging. Multiply by \(Z_Y=O(\log Y)\).

## 3. Summable footprints for countably many anchors

Assign each rule one integer representative \(e_q\equiv a_q\bmod q\). Assume there is a fixed \(C\ge1\) such that every active hit at \(n\) satisfies \(1\le n-e_q\le Cn\). This holds, for instance, with the usual clocks \(q\) and nonnegative canonical representatives, or with \(|e_q|<q\) and any clocks at least \(q\). For each distinct representative \(e\), let \(\mu_e\) be the Haar measure of the unactivated union of its rules, equivalently the periodic Haar limit for the union of multiples of \(\{q:e_q=e\}\) after translating by \(e\). If
\[
\sum_e\mu_e<\infty,
\tag{5}
\]
then \(U_\tau\) has logarithmic density equal to its full, unactivated finite-prefix Haar limit.

**Proof.** For \(n\le X\) hit by the group \(e\), the positive integer \(m=n-e\le CX\) is divisible by some modulus of the group; moreover \(1/n\le C/m\). Apply (4) to the union of multiples from this group with \(q\le CX\) (all others cannot hit \(m\)). The harmonic mass from the entire group is at most \(C H_{CX}\mu_e\). Thus (5) controls the tail of the groups uniformly, by an ordinary union bound.

For finitely many retained groups choose a finite rule prefix. Beyond the largest clock in that prefix, an additional hit from one such group not already covered by the prefix of that group must lie in its finite divisibility union (through \(CX\)) minus its prefix union. Apply (3) to this masked event and then the same weight comparison. The bound is at most \(C Z_{CX}(\mu_e-\mu_{e,\mathrm{prefix}})\) for \(X\) large enough that every selected modulus is at most \(CX\), plus a fixed finite initial cost. For each retained group the Haar gap decreases to zero; there are only finitely many of them. First make the remaining-group sum small, then make the retained Haar gaps small. Hence the full union is approximated from within by finite active unions in upper logarithmic error. Their logarithmic densities equal their periodic Haar measures because each clock is finite. Taking the finite-prefix limit proves the claim. In particular the sum in (5) need not be a sum of reciprocal moduli.

**Example.** For each even \(j\ge2\), take every \(q=2^j p\) with \(p\) odd prime and take \(e_q=2^{j-1}\). Use the original clocks \(q\). The carriers \(n\equiv 2^{j-1}\pmod{2^j}\) are disjoint. The footprint of group \(j\) is \(2^{-j}\): after the carrier is imposed, almost every integer in Haar measure has at least one odd prime divisor in its quotient. Thus (5) holds with sum \(1/3\), although the reciprocal sum already diverges for any one \(j\). No finite palette of the earlier affine anchors \(q\mid B a_q-A\) covers these rules: for fixed \(j,A,B\), infinitely many of its primes can be covered only if \(A=B2^{j-1}\). This example is also handled by elementary periodic carriers; the summability theorem itself does not require any one finite-period carrier for an anchor group.

The remaining obstruction in #25 is not removed: a general family may require too many anchors for (1) or (2), and its anchor footprints need not be summable. In particular none of the estimates bounds a union of an unbounded number of unrelated shifted-multiple tails just by the Haar measure of their joint union.
