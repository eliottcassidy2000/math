# Rees carry decoupling on the square-root (fluctuation) scale

Extends [coarse carry decoupling](https://github.com/eliottcassidy2000/each-problem/commit/d6594032d61993b174aaf4d38b655ff834704a39) and keeps the exact-carry obstruction of [two Rees marks](https://github.com/eliottcassidy2000/each-problem/commit/0f9995092d4e89d9aa91edb1477d75a37966b748). Source is the pinned [Plasma profile and composition theorem](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/ballot_continuations.tex). In particular the profile theorem sums relative errors over all profiles, with arbitrary fixed exterior letters.

Uniformly over compositions of m with k parts, k/m in [kappa,1-kappa], put
```
S=W_k/3^k=sum_i [2^(-s_i)]_(3^i)/3^i,
Q=floor(S), Y=W_k mod 3^k, P=2^p.
```
**Theorem.** For every sufficiently small fixed zeta>0, p<=b(kappa,zeta)m, there is a coupling (Y mod P,Q) with (U,Q') where U is exactly uniform modulo P and independent of Q', Q' has the actual carry marginal, such that for every H>0
```
P(Y mod P != U) <= O_(kappa,zeta,H)(m^(-H)),
E|Q-Q'| <= 1+ sqrt(floor(zeta*m))/2,
P(|Q-Q'|>1+t) <= 2 exp(-2t²/floor(zeta*m)).
```
Thus for every p=o(m) the residue decouples at the **sqrt(k) fluctuation scale**, under the mixed coupling metric P(residue mismatch)+E|Q-Q'|/sqrt(k). This tends to zero uniformly in the indicated k range. Centering Q by any deterministic number does not affect the result. Unlike the previous O(zeta*k) diameter charge, only O(sqrt(zeta*k)) is charged.

## Proof: preserve the actual mixed-pair profile before redrawing

Freeze all letters outside the last L=floor(zeta*m) positions; condition on the number of remaining ones (forced by the total k). As in the coarse theorem, the exterior is good except for exponentially small mass: the remaining count h satisfies h/L in [kappa/2,1-kappa/2]. On a good exterior, use the independent constant bias h/L and condition on its total at the mean (cost polynomial). This yields exactly the original uniform slice. Pair consecutive positions inside the suffix; keep their sums, and any unpaired bits fixed. Call the combined exterior-and-profile register F. Under the actual uniform composition law, all mixed-pair orders are independent fair bits conditional on F (also on bad exteriors).

The pinned profile estimate, summed over its profiles, with ell=p and I=[0,1), gives
```
E_F TV(Law(Y mod P | F), Unif(P))=O_(kappa,zeta,H)(m^(-H)).
```
Indeed divide the summed relative error by the slice probability and average over good exteriors; exclude bad exteriors by their mass. This is an average claim, not pointwise uniform conditional on every rare profile.

Conditional on F, each mixed pair contributes exactly one one of a fixed rank i, with two possible suffix lengths. Switching its order changes only that one summand of S; it cannot alter ranks or suffix lengths of any other one. Every summand is in [0,1), so S=s_F+sum_{j=1}^J d_j B_j with |d_j|<1, B_j independent fair bits, J<=L/2. This is a real linear form, unlike the modular digit characters used to prove uniformity.

Couple Y mod P maximally to U conditional on F, so U is uniform in every fiber. Independently sample another full set of mixed orders in this same fiber, compute S',Q'. U is independent of F and of the redraw, so (U,Q') is an actual product and Q' has the correct marginal. The original and redrawn real sums are independent conditional on F. Their difference has conditional variance sum d_j²/2<=J/2<=L/4. Thus E|Q-Q'|<=1+sqrt(L)/2 by Cauchy–Schwarz and rounding. Hoeffding on the 2J independent centered terms of respective ranges |d_j| gives P(|S-S'|>t |F)<=2exp(-t²/J)<=2exp(-2t²/L), with trivial interpretation at J=0. Flooring changes difference by less than one. Average over F, then for p=o(m) let zeta→0 diagonally; this establishes the fluctuation-scale limit.

## Consequence for bins (dithered, not exact integer carries)

For a positive bin width w, introduce a shared independent offset uniform on [0,w), and replace Q by floor((Q+offset)/w), likewise Q'. Conditional on Q,Q', the bin-disagreement probability is at most min(1,|Q-Q'|/w). Hence the joint law of the low residue and the dithered carry register (including the offset) is at TV distance at most the mismatch bound plus (1+sqrt(L)/2)/w from the corresponding product model. For p=o(m), any w>=c sqrt(k) with fixed c>0 gives vanishing TV by the preceding diagonal selection. Without dithering, a deterministic boundary requires an additional anti-concentration bound. No exact-Q slice, normal carry limit, or actual repeated orbit renewal is proved.

## Archive mechanism

[July coupled two-band transport](https://github.com/eliottcassidy2000/math/commit/5ab0e00944a230c2142ddd091810c37e403539a0) distinguishes keeping both fiber registers from just clipping a shared interval. [Conditional Gaussian reserve](https://github.com/eliottcassidy2000/math/commit/a1a23b41d3fe622113c9dc1e5ddf89f2bfcb3461) assumes exchangeability and asks for actual count fluctuation. Here conditional independence of *mixed orders* is literal, as opposed to exchangeability of arbitrary profile-conditioned labels. The [Lagarias parity bijection](https://doi.org/10.1080/00029890.1985.11971528) and Plasma's pinned profile theorem are the arithmetic mixing input. The real carry concentration is a separate elementary calculation, so these marginal transforms cannot certify an infinitely renewable clock.
