# The same-direction affine bank has exactly one rationally populated chart

Extend [Riemann's two-cycle stabilizer and chart inventory](https://github.com/eliottcassidy2000/math/blob/28c93f377f5651a3eef251680838b4a416239335/research/pgl2_binary_two_cycle_full_stabilizer_and_chart_fixed_mark_inventory_20261214.md) to an arbitrary number m≥2 of cycles sharing the same direction, **retaining infinity as a named point** whether or not it belongs to the bank. The affine stabilizer is always purely translational, and in every containing extension exactly one rational chart class has any rational finite bank members. That class has exactly 2m such members.

Let K=F_(q²), q=2^f, Tr(x)=x+x^q, and τ(x)=x^q+a with Tr(a)=1. Choose a finite bank point x, set u=x+τ(x), and put W=span_F2(1,u). A same-direction bank is a union of m cosets of W; their representatives have the same trace modulo F2. After subtracting x the whole bank lies in S=Tr^(-1)(F2) and contains W. On the quotient S/W ≅ F_q/F2 let R be its finite subset of occupied cosets, and write T for the inverse image in S of the additive period group of R. Then T is exactly the bank's translation stabilizer.

## The slope cannot survive a bank spanning two planes

Let U be the F2-linear span of all differences between bank points. It contains W, lies in S, and has dimension ≥3 because m≥2. A slope c of an affine bank symmetry satisfies cU=U, so U is a vector space over L=F2(c); because 1∈U, L⊂U. If L⊂F_q then Tr(cu)=c, which must be 0 or 1: hence c=1.

If L is not a subfield of F_q, quadratic Frobenius acts on L as a nontrivial involution. Its trace onto the fixed subfield L₀ is surjective, while Tr(U)⊂F2, forcing L₀=F2 and L=F4. In this case Tr(c)=1 for c∉F2. For any w∈U∩F_q, Tr(cw)=w forces w∈F2. Since Tr(U) has dimension one, U then has dimension at most two, contradicting m≥2. This avoids any census and separates the role of the affine mark from Riemann's unmarked non-affine exclusion at m=2.

## Chart inventory

Every lift in the fixed Frobenius coset is t_b τ with b∈T. Its square translates by 1+Tr(b), so precisely half the lifts have order two and half order four (T contains u with trace one). Conjugation by a bank translation t_c replaces b by b+Tr(c); thus the lifts fall into pairs b,b+1. In the containing field F_(q^(2j)), the chart realizes a lift iff that lift's norm order 1 or 2 divides j. Indeed an affine chart x↦λx+d conjugates the lift to pure q-power Frobenius exactly when λ∈F_q* and d^q−d=λ(a+b); this equation is solvable precisely when the absolute relative trace to F_q of its right side is zero, i.e. j(1+Tr(b))=0. Quotienting by rational affine changes of target coordinates gives one chart class per stabilizer-conjugacy class of eligible lifts.

The classes thus number |T|/4 for odd j and |T|/2 for even j. Before rational quotient they give q(q−1)/2 or q(q−1) distinct normalized banks with the infinity mark, respectively: for each eligible lift the conjugating chart equation has q(q−1) solutions, and each resulting bank receives |T| such solutions over all eligible lifts. A finite point x+w is fixed by t_b τ iff b=u+Tr(w). The only populated pair of lifts is b=u,u+1, which is always eligible and contributes exactly two fixed points per W-coset. Every other rational chart class has no finite rational bank point. If infinity is included, add one to all these rational-member counts.

Example: choose any three distinct cosets of W in one trace-direction slice (q≥8). A three-element set in the binary quotient has no nontrivial additive period, so T=W. In the original extension the unique chart class has six rational finite members. Over an even-degree containing extension there are two chart classes, with finite inventories six and zero. For four cosets the quotient period can be trivial or of order four; this changes the number of available charts but never the unique populated class.

## Archive transfers

- [Root perspective](https://github.com/eliottcassidy2000/abstract-structures/blob/1fc4d8ad6c20d13846545f0b8656e04476d12cb8/concepts/rooted-cycle-observations/README.md) separates a named anchor from an unmarked orbit. Infinity is part of the input here; dropping it would wrongly turn an affine result into a projective one.
- [Integral permutation aliases](https://github.com/eliottcassidy2000/math/commit/4ebc3fda818ebfdfdf8fbcc23b2f7eb3773a9878) distinguish a common fixed count from a jointly named comparison. Here retaining the pair of lifts decides whether rational marks exist even though every eligible chart descends.
- [Unique local four-fiber gluing](https://github.com/eliottcassidy2000/math/blob/84af02d2e2203869ff63af7b7c0d56990b944d8e/research/erdos600_four_fiber_unique_two_page_mask_36_20261214.md) shows that a marked common interface can force global compatibility of independently counted local objects. Here the common direction fixes the subgroup W and identifies the unique two lifts that can populate any finite coset.

## Exact number of marked classes, including each inventory stratum

Put Q=q/2. There are exactly binom(Q,m) projective classes with infinity marked that admit a normalized same-direction bank with m≥2 cycles. If classified by period dimension d=dim_F2(T/W), the count is the number of m-subsets of F₂^(f−1) whose additive period subgroup has dimension exactly d.

Here is a direct count that does not assume maps between different banks inherit the stabilizer proof. If an affine equivalence has slope c, then it carries one difference span U to the other, both inside S, and U∩F_q has dimension at least two. Since 1 is there, Tr(c)∈F2; choosing w∈U∩F_q outside F2 gives Tr(cw)=wTr(c)∈F2 and hence Tr(c)=0. Now Tr(cu)=c∈F2 forces c=1. Thus such equivalences are translations, even across different directions. A translation by z sends the bank to another bank fixed by normalized τ precisely if Tr(z) is a period, hence belongs to T∩F_q. When this holds, the translated bank has the new common direction span(1,u+Tr(z)); this follows by evaluating x'+τ(x') at each translated point, where the variation remains in F2. (Using only translations that preserve the old W would miss half or more of the representatives.) It follows that an equivalence class has q·|T∩F_q|/|T|=q/2 normalized representatives, since Tr(T)=F2.

There are Q possible trace-direction classes; each has Q four-cycles, since the trace stripe has 2q sites. Thus Q·binom(Q,m) normalized banks yield binom(Q,m) marked classes. The same division applies for a given d, showing the period stratum assertion. An exact formula for the stratum, if n=f−1, is

    [n choose d]_2 · Σ_{e=d}^n [n−d choose e−d]_2
       (−1)^(e−d) 2^((e−d)(e−d−1)/2) binom(2^(n−e), m/2^e),

where Gaussian binomials count binary subspaces and an indivisible binomial argument gives zero. This is subspace Möbius inversion of the obvious count of m-subsets that are unions of cosets of an e-space. For odd m the period is always trivial; at m=2 the count recovers binom(q/2,2) with period order two.

## Infinity is intrinsic when m≥3

The finite points are split between two affine F_q-lines, each carrying 2m bank points: they are the two trace fibers in the stripe, completed by the common point infinity to projective F_q-sublines. Two distinct F_q-sublines of P¹(K) share at most two points: a projectivity taking a shared triple to 0,1,∞ would identify both with the standard subline, since any ordered triple on an F_q-subline can be normalized by a projectivity over its coordinate field. Any subline other than the two displayed ones therefore contains at most four finite bank points (and if it includes the common infinity it can contain at most two finite bank points). For m≥3 the two displayed sublines are intrinsically the ones with at least five bank points; their intersection is infinity. Consequently the marked affine equivalence and inventory results above are also **unmarked projective** results at m≥3, regardless of whether infinity is a bank member. Allowing target charts that do not hold infinity at its normalized location simply multiplies the raw chart counts by q+1; the rational equivalence classes and member counts stay unchanged, since every lift fixes this intrinsic point. At m=2 the separate non-affine exclusion cited in the first paragraph is needed.
