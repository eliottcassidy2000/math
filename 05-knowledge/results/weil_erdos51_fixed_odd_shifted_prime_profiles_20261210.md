# Erdős 51: exact least-inverse asymptotics on any fixed odd part

December 10, 2026. [Conjectures.io #51](https://conjectures.io/problems/erdos51-erdos-51) asks whether the least inverse-totient ratio is unbounded. The [existing smooth-shifted-prime approach](https://erdosproblemaday.com/day/51-a-no-answer-needs-smooth-shifted-primes) studies finite exact covers and the consequences of finite prime supplies. The repository's [fixed odd prime example](https://github.com/eliottcassidy2000/math/commit/ad2ed4c5c1506d5fcd5a90f2f4ddb78afb74885e) supplies an unconditional forced-even subsequence for a selected prime odd part. Here is a general finite-profile reduction of the **liminf** on every fixed odd part, conditional only through the prime-channel inputs, with a separate sharp test for the limsup.

Fix an odd positive integer b such that some \(2^k b\) is a totient. Let \(L(a)\) be the least inverse of a. Once one such exponent occurs every sufficiently large k occurs: start with any odd factorization of a preimage and absorb extra 2-adic weight into a power of two. Write \(R_k=L(2^k b)/(2^k b)\).

## Finite profile and its cost

Ignore singleton Fermat primes for the moment; they consume no odd budget. For each \(p\mid b\) choose exponent e≥0, taking either no copy or the finite menu of odd contributions
\[
b_p(e)=p^{e-1}(p-1)_{\mathrm{odd}}\mid b\qquad(e\ge1).
\]
A singleton Fermat prime is omitted from this menu, since it has contribution one and cost greater than one. The cost of choosing any other positive exponent is \(p/(p-1)\). A prime not dividing b can have only exponent one in a preimage. Such a prime either is Fermat or belongs to a unique channel
\[
C_d=\{\,1+d2^j\text{ prime}:j\ge1,\ 1+d2^j\nmid b\,\},\qquad 1<d\mid b.
\]
Use \(m_d\) distinct primes from channel d; their joint odd contribution is \(d^{m_d}\). A profile consists of the finite-menu choices and the nonnegative \(m_d\), with their odd contributions multiplying to b. There are finitely many profiles since \(d\ge3\). In a finite channel its infimum cost for \(m_d\) copies is the product of \(p/(p-1)\) over the \(m_d\) largest primes, or infinity if there are too few. In an infinite channel the infimum is one, even for repeated demand, since distinct primes can all be taken arbitrarily large. The cost of a profile is the product of these costs and its finite-menu costs. Let B be the minimum cost, and \(B_\infty\) the minimum restricted to profiles assigning positive demand to at least one infinite channel, with empty minimum infinity. These are mathematical formulas in the channel inputs, **not** an algorithm to certify finiteness of those channels.

## Exact lower envelope and liminf

The best even inverse ratio is nonincreasing in k once feasible and tends to \(2B\). For the lower bound, the even factor contributes 2, and singleton Fermat primes cannot improve this. Dropping them from an even inverse and increasing its power of 2 preserves the totient and lowers the ratio. For the upper bound fix any finite actual realization of a profile, of dyadic weight w, and multiply its odd product by \(2^{k-w+1}\) whenever \(k\ge w\). This realizes exactly \(2^k b\) at twice that profile realization's cost. Taking better realizations proves convergence.

The full ratio satisfies
\[
\liminf_{k\to\infty}R_k=
\begin{cases}
B,&\text{if there are infinitely many Fermat primes};\\
\min(2B,B_\infty),&\text{if there are finitely many Fermat primes}.
\end{cases}
\]
For the first case every inverse costs at least B, and a sequence of odd realizations approaching B can be made to have increasing dyadic weight and unchanged limiting ratio by appending an unused Fermat prime tending to infinity. For the second case, in any odd inverse along unbounded exponents, some non-Fermat prime outside b must be unbounded: the frozen menus, the finite stocks of Fermat primes, and bounded outside primes can supply only bounded dyadic weight. Passing to one of finitely many profiles, a channel of positive demand is therefore infinite. This bounds the odd subsequential liminf below by \(B_\infty\). Conversely any such profile can approach its cost along odd realizations of unbounded weight, by using distinct growing primes in its infinite channels. Combine with the even envelope. In particular if all channels and the Fermat primes are finite, all sufficiently large exponents have best inverse ratio exactly \(2B\): odd inverses have bounded weight and the finite minimum among even profiles is attained and then can be padded indefinitely.

For an unconditional coarse bound across all b, at most \(\Omega(b)\) odd primes in any inverse consume nontrivial odd budget, because their contributions multiply to b. Their product of costs is at most \(\prod_{i\le\Omega(b)}q_i/(q_i-1)\), with \(q_i\) the increasing odd primes. All the other factors together cost at most 2 in a *least* inverse: either the factor 2 is absent and the Fermat product is bounded by \(\prod_{j\ge0}(1+2^{-2^j})=2\), or the factor 2 is present and all singleton Fermat factors can be removed as above. Hence \(R_k\le 2\prod_{i\le\Omega(b)}q_i/(q_i-1)\). The search for unbounded ratios must leave every bounded odd-multiplicity strip.

## A finite digital test for the limsup

Suppose all the channels with \(d>1\) are finite. There are then finitely many possible dyadic weights H of the odd part configurations *after* removing singleton Fermat primes. Keep all actual choices for this count, not just the cheapest. Odd inverse exponents are contained in \(H+\{\sum_{j\in J}2^j:J\text{ a finite subset of Fermat prime indices}\}\). Containment is all that is needed; singleton Fermat primes already present at higher exponent may not be added twice.

Let \(c(h)\) count the composite Fermat indices below h. Modulo \(2^h\), each fixed offset in H can occur in only \(2^{h-c(h)}\) residue classes of an odd inverse. Thus a fraction at least \(1-|H|2^{-c(h)}\) of residue classes have no odd inverse. If \(|H|<2^{c(h)}\) at any finite h, one gets a positive-density forced-even subsequence and \(\limsup R_k=2B\) by the even envelope. For b=1, H consists of zero and \(F_5\) already supplies a missing bit. This digital test makes no assumption that all larger Fermat numbers are composite. The distinction between a hypothetical sixth Fermat prime and \(F_6\) is essential here.

The theorem does not decide #51, the existence of any infinite \(C_d\), or the existence of a sixth Fermat prime. A concrete next proof target is to force a low-weight missing residue after allowing *all* offsets H in a nontrivial odd family, or prove such an offset bound without assuming finite channels.

## Finite replay and archive draws

An integer product DP processes each odd prime once (choices: skip or choose one admissible power), retaining the least product at each totient whose odd part divides b and whose dyadic exponent is at most 12. Then enumerate the possible final power of 2. An independent totient sieve through 600,000 agrees for all 208 inputs \(2^k b\), odd \(1\le b\le31\), \(0\le k\le12\): 176 attained, and the maximum ratio on this test board is \(11985/5888\). The coarse bound above guarantees that the sieve covers all possible least inverses on this board: \(\Omega(b)\le3\) and \(2^kb\le126976\), giving \(L\le 555520\). The finite check is not evidence for infinitude or finiteness of a channel.

* [Lucas summand geometry](https://github.com/eliottcassidy2000/math/commit/e992a76d60dac6308eecc55ff4983922f50751b4): keep distinct incoming decompositions. The forced-even residue test counts the offsets of all odd configurations, not merely those optimizing the ratio.
* [Smith run tomography](https://github.com/eliottcassidy2000/math/commit/623e5275937ce548f7147b786027f0a6e9af001e): keep inventories rather than a total. Here the vector \((m_d)_d\) distinguishes repeated demand on one infinite channel from demand on several finite ones.
* [Metagraph fiber codec](https://github.com/eliottcassidy2000/math/commit/464f59eb5aaee87e2b345ebe9bc3e7893879bb13): retain boundary information when compressing a fiber. Passing to a single profile cost loses whether the realization can escape to unbounded dyadic weight; the extra minimum \(B_\infty\) retains exactly that distinction.
