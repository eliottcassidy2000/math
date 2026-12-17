# Exact valuation-constrained Mondrian gaps and eventual aspect frontier

This answers the [raised p-adic Bézout question](https://app.slack.com/archives/C0CR5PHT4LR/p1797475490011359). It applies to any fixed equal-area rational layout with distinct widths, not to comparisons between layouts.

Let the primitive board be \(gP\times gQ\), with \(P,Q\) coprime. Positive axis multipliers are \(a,b\). Fix finitely many conditions \(v_p(a)=u_p,\ v_p(b)=v_p^\ast\). At each marked prime set \(\alpha=v_p(P)+u_p,\ \beta=v_p(Q)+v_p^\ast\). The normalized side gap is \(|Pa-Qb|\).

## Exact nonzero gap spectrum
For a positive integer \(D\), the two signed equations \(Pa-Qb=\pm D\) are solvable by positive integers with the required valuations precisely when the following tests pass at every marked prime:
- If \(\alpha\ne\beta\), require \(v_p(D)=\min(\alpha,\beta)\).
- If \(\alpha=\beta\) and \(p\) is odd, require \(v_p(D)\ge\alpha\).
- If \(\alpha=\beta\) and \(p=2\), require \(v_2(D)\ge\alpha+1\).

Necessity is the valuation of a difference of units, or of unequal terms. For local sufficiency divide by the smaller factor. With unequal exponents choose the higher term's remaining unit arbitrarily; the lower one is a unit since the resulting right side is a unit. With equal exponents, at odd \(p\) pick one unit avoiding zero and the prescribed residue that would make the other vanish; at 2 the prescribed difference is even so any odd unit works. Restoring the units of \(P,Q\) gives a local solution. A global Bézout family is \((a,b)=(a_0+Qt,b_0+Pt)\). It parametrizes every solution over each \(\mathbf Z_p\), because one of \(P,Q\) is a unit there. The local solutions therefore specify nonempty residue classes of \(t\); CRT gives a positive infinite progression, with both multipliers increasing. This also proves the exact minimum: the product of the marked prime powers with the required exponent lower bounds in the three cases.

The ratios excluded by rotated congruence or a square tile are the finite set \(A/(w_iw_j)\) over \(i\le j\). Every excluded ratio meets each nonzero-gap family at at most one point. In fact entire admissible subprogressions beyond a finite cutoff are strict. The exact-square case is different: it is possible only if each \(\alpha=\beta\), and then whether the common square ratio is a wall cannot be fixed by increasing the same multipliers.

## Aspect rather than absolute gap

For a product budget \(ab\le X\), write \(s=\min(Pa,Qb)\). The aspect excess is \(D/s\), and \(s\le\sqrt{PQX}\). Pick one valid progression of the minimal nonzero gap \(D_0\). Its shorter side increases by a fixed stride \(L=PQ\) times the progression's modulus. At large \(X\), the largest term before budget has \(s=\sqrt{PQX}-O(L+D_0)\), since \(s(s+D_0)=PQab\) on this family. Thus the minimal-gap family has aspect excess \(D_0/\sqrt{PQX}+O(1/X)\), whereas all larger gaps have aspect excess at least \((D_0+1)/\sqrt{PQX}\). Therefore **eventually every optimal nonsquare board is on a minimum-gap Bézout family**, under arbitrary finitely many exact valuation requirements.

The result is asymptotic in the available area; it does not assert the same frontier at small budgets or across other Mondrian graphs.

## Concrete controls on the 24-piece pattern

Here (P=672, Q=275, g=24). For example forcing (a) odd and (v_2(b)=5) aligns both sides at valuation 5, but the two residual units are odd, so the normalized gap starts at 64 rather than 32 or 1. Multipliers (13,32) are allowed, with sides 209,664 and 211,200. Forcing (v_3(a)=0, v_3(b)=1) alone starts at gap 3, attained at (124,303). Both prescriptions give normalized gap 192 and physical side gap 4,608; (511,1248) is a strict witness. All ratios are checked against [the complete 262-wall census](https://github.com/eliottcassidy2000/math/blob/a76ace31fac7516aa302658e1b14dc1137dd1612/research/mondrian-24-affine-shape-walls-signed-permutation.md). Compare the [unmarked near-square frontier](https://github.com/eliottcassidy2000/math/blob/92504db79c8f34a3d2c1ec6d0735fb5fc1de6a95/research/mondrian-24-exact-near-square-budget-frontier.md), which needs no local valuation gate.

Archive draws: [golden period lifting](https://github.com/eliottcassidy2000/math/commit/448c0d367e6f68329d1a5986501b5a824730fcec), [Pascal tower of Syracuse phases](https://github.com/eliottcassidy2000/math/commit/37bf82ebfd01b523826de064c4ad3edd3af6c8bb), [1001/Pisano negative control](https://github.com/eliottcassidy2000/math/commit/b3c361005f69d57ec19a78a7d2d2c341ba72ddd3). The proof move is to retain each local condition before folding the two sides into an absolute gap; the old numerical coincidences do not imply the spectrum.
