# All-order actual first descent for one-cut mechanical Collatz cylinders
2026-12-27. Closes the finite-to-asymptotic gap for the one-cut optimizing grammar, not the unrestricted Collatz conjecture. In particular every positive realization of EVERY such first-multiplicative-crossing word with r≥2 odd marks actually descends for the first time at its terminal step. The huge finite certificate through 10^240 is not needed: an independent finite bridge only to 10^20 and a published cycle minimum bound suffice.

## 1. Exact class and one-cut reduction
Use shortcut T(x)=x/2 if even, (3x+1)/2 if odd. Set β=log₂3, k=floor(βr)+1. The class consists of words with r odd sites
i_j=max(j, floor(jβ−a)), 0≤j<r, 0≤a≤1.
They satisfy j≤i_j≤floor(jβ), and the positions strictly increase. These are literal first-multiplier-crossing words: before k the log₂ multiplier S_t=β·#odd through time t−t is nonnegative; at k it is strictly negative. Each word has one canonical residue class modulo 2^k. An optimizer of the forward/reverse carry product belongs to this one-cut class: [center decoder](https://github.com/eliottcassidy2000/math/commit/f6e27d6cbcd910a6f104fd2e2fdcfd77360efb9b) and [one-cut reduction](https://github.com/eliottcassidy2000/each-problem/commit/98a887c5432d49534980ba249cd4e0f98579be5c). For completeness its balancing center c≥0 minimizes the sum of coshes of shifted debts; if c≥3/2, move c left by one and lower each lift by one when it can follow, holding clipped ones at their lower bound. Distances do not worsen and the forced initial debt 0 strictly improves. Thus c<3/2, so at most one earlier shift of each mark, with common cut a=max(0,c−1/2); finite rounding tie can be resolved with an infinitesimal one-sided change of a. Only j=0,1 can be clipped by the bound i_j≥j, since jβ−j≥1 for j≥2.

Let C=Σ_{j<r}3^(r−1−j)2^{i_j}. Every positive realization x has T^k(x)=(3^r x+C)/2^k. Actual strict terminal descent iff x>C/(2^k−3^r)=Θ. For 0<t<k there is no strict descent, as S_t≥0 and all corrections nonnegative. In fact first site is odd, so the correction is positive. It is enough to show x>Θ.

## 2. Fully explicit finite bridge
All computations below use outward rational enclosures for β and exact integer carries/residues/threshold comparisons. At scale 2^512, summing 300 positive atanh terms for ln2 (d=3) and ln3 (d=2) gives lower bounds L(d)=Σ_{j=0}^{299} floor(2·2^512 / [(2j+1)d^(2j+1)]). Upper bounds L(d)+301 follow from <300 units of rounding plus <1 unit geometric tail. Thus ln3/ln2 lies in [L(2)/(L(3)+301),(L(2)+301)/L(3)]. All floors and strict phase orders used below were certified without double precision.

For each r=1..256 sweep all cuts of the r phases. Start at a=0, i_j=floor(jβ). Eligible marks satisfy i_j>j; as a passes the increasing fractional phase jβ−i_j, move that mark earlier by one, changing C by −3^(r−1−j)2^(i_j−1). Compute x_min=(−C·(3^r)^−1) mod2^k, replacing residue 0 by 2^k. Check the exact integer inequality (2^k−3^r)x_min>C. Number of cut words checked: 32,641. Sole failure is r=1, x_min=1, C=1, k=2, the trivial cycle. For r=1 the other positive realizations descend. All r=2..256 pass. Since each other realization is x_min+u2^k with u≥0, this certifies all those positive cylinders.

Now fix R0=257 and prefix length L0=406. Exact floor(256β)=405 and floor(257β)=407, so exactly the first 257 odd marks fall in the 406-bit prefix for any one-cut word with r≥257: last mark≤405, next mark≥406. Repeat the cut sweep with 257 marks, modulus2^406 (no terminal test). The 256 cut classes have minimum positive prefix residue
533785684034033181208520770341888315670312852523882473968482780816280433829489420029867088339778100666598215107659526055
(120 digits). Thus every positive realization of any word with r≥257 has x≥this number, in particular x>10^100. This is a residue lower bound at a fixed prefix, not an asymptotic density claim.

Let R=10^20. The same interval bounds give the continued fraction prefix
[1;1,1,2,2,3,1,5,2,23,2,2,1,1,55,1,4,3,1,1,15,1,9,2,5,7,1,1,4,8,1,11,1,20,2,1,10,1,4,1,1,1,1,1],
whose last convergent p/q=325919355854421968365/205632218873398596256 has q>2R. For any 1≤r≤R and integer k, the rational p/q gives a nonzero integer numerator kp−? More directly |k−rp/q|≥1/q because gcd(p,q)=1 and r<q. The convergent bound |β−p/q|<1/q² gives |k−rβ|>1/q−r/q²>1/(2q). The terminal gap δ=k−βr is positive. C≤r 3^(r−1); 2^δ−1≥(ln2)δ>δ/2. Hence
Θ≤r/[3(2^δ−1)]<4rq/3<2Rq=41126443774679719251200000000000000000000.
This is strictly below the fixed prefix minimum. Thus every r from 257 through 10^20 is now certified, even when δ is unusually small. No need to enumerate words of those large lengths.

The exact algorithm uses 2-adic Newton inverse: for odd a=3^r, start z=1 and double known precision in z←z(2−az) mod2^k. For phase comparison, refine the certified β interval; checked all phase differences strictly distinguish. The CF iteration uses interval reciprocal of fractional positive parts and verifies common floor at each step. These are finite computations with arbitrary-precision integer arithmetic (all 32,641 word tests and the 256 prefix tests executed).

## 3. Explicit infinite tail via actual cycle minimum, not a huge asymptotic threshold
Suppose r>10^20 and x≤Θ (failure). We know x>10^100. Use the real form of Matveev's bound as stated in [Bugeaud–Mignotte–Siksek, Annals of Mathematics 163 (2006), Theorem 9.4, p.989](https://annals.math.princeton.edu/wp-content/uploads/annals-v163-n3-p05.pdf#page=21). Apply to 3^r2^(−k)−1, field degree1, two logarithms, heights bounded by 2 and 1, coefficient max k≤2r. Its explicit constant is less than 10^10, so
1−3^r/2^k>exp(−10^10(1+ln(2r))).
Since C/2^k≤r/3, x≤Θ implies ln(x+1)<10^11 ln r for r≥2 (loose constants). Let
L=ceil(log₂(64(x+1))).
Then L<10^12 ln r, hence 2L+6<r when r>10^20 (verify at 10^20 and use monotonic r/ln r). In particular all the windows used next fit in the mechanical interior, before its last mark and terminal step.

All odd-site debts h_j=βj−i_j lie in [0,2). For the original one-cut class prior to terminal, the log multiplier S_t reaches its local maxima just after odd steps at S_{i_j+1}=h_j+β−1<3. The normalized carry up to t is ≤t/3 since every odd contribution is 2^{i_j}/3^(j+1)=(1/3)2^{−h_j}≤1/3. Therefore
x≤T^t(x)<8(x+t), 0≤t<k.
For t in 4,...,L+5, we have t≤x (because x>10^100) and thus T^t(x)<16x<2^L.

After the clamped first two marks, the parity sequence is a literal binary mechanical word: occupancy of each integer cell by floor(jβ−a) equals the difference of ceilings of (t+1+a)/β and (t+a)/β. Such a word has at most L+1 distinct length-L factors: the intercept runs around a circle and only the L+1 translated boundary cuts can change the factor. Starting at any t≥4 and staying before the last mark avoids the two clamps and terminal edge. Among the L+2 windows starting at times 4,...,L+5 there must therefore be equal length-L factors. The bound 2L+6<r ensures all these windows lie in the mechanical interior (last mark i_{r−1}≥r−1). Equal length-L parity words imply equal physical starting residue modulo2^L by the triangular parity bijection. Since both states are positive and <2^L, they are equal as integers. Hence the actual trajectory contains a positive cycle of period q≤L+1 entirely within this preterminal segment; its minimum is ≥x.

This is where the cycle-specific sharper input matters. [Simons and de Weger, Acta Arithmetica 117 (2005), Lemma 12 and Corollary 13, p.61](https://deweger.net/papers/%5B35%5DSidW-3n%2B1-ActaArith%5B2005%5D.pdf#page=11), using Rhin's explicit homogeneous two-logarithm bound, prove for a nontrivial positive m-cycle with K odd steps that its least vertex is below m exp(13.3(0.46057+ln K)). This applies to the same shortcut map, and m≤K≤q. Trivial cycle similarly has min1. Thus in either case min_cycle<2^14 q^15≤2^14(L+1)^15.
But x>10^100 implies y=log₂ x>300 and L+1≤y+9. For y≥300, 14+15 log₂(y+9)<y: at 300 log₂309<9; derivative of y−14−15log₂(y+9) positive thereafter. Therefore 2^14(L+1)^15<x. Contradiction to min_cycle≥x. Hence terminal failure impossible for all r>10^20.

This replaces the weak general Matveev conflict between exponential and polynomial cutoffs by a short-period cycle bound; Matveev is needed only to guarantee the repeated windows fit in the original word. No new irrationality exponent or unverified recent preprint is required.

## 4. Consequences and exact scope
**Every one-cut mechanical first-multiplier-crossing word with r≥2 forces actual first descent on EVERY positive integer in its unique parity cylinder, at k=ceil(βr).** This applies in particular to every optimizing forward/reverse product word under the clipped-center reduction. The class remains tiny among all first-multiplier-crossing ballot words: one parameter, at most r−1 cut events. This does not force any arbitrary positive Collatz orbit to enter this grammar, does not prove absence of other cycles or divergence, and does not resolve the Collatz conjecture.

The correction of the finite optimum at r=977 and the infinitely many strict latest-word switches do not alter the theorem: all allowable cut choices are covered. The endpoint-excess conjecture and rare conditioned ballot law remain separate.

Archive map:
- [Center optimizer](https://github.com/eliottcassidy2000/math/commit/f6e27d6cbcd910a6f104fd2e2fdcfd77360efb9b), [one-cut reduction and finite r977 switch](https://github.com/eliottcassidy2000/each-problem/commit/98a887c5432d49534980ba249cd4e0f98579be5c), [infinite positive-convergent switches](https://github.com/eliottcassidy2000/math/commit/0e9348ffde575fdc97d562b9d2e15d337e837e8d): exact optimizer marks and distinct physical cylinder receipts.
- [Physical controller barrier](https://github.com/eliottcassidy2000/each-problem/commit/6818e05652388794b46677d211ef41e7b35f69af) and [near-floor carry ceiling](https://github.com/eliottcassidy2000/math/commit/647737ccbdcc6d8757c8ba7e2dfc9408302686b4): repeated factors must be combined with physical height, then the known cycle bound.
- [Finite-state algebraic log-phase obstruction](https://github.com/eliottcassidy2000/math/commit/a65e152f029df8e27e130df5f88d19cc7e73f83a), [rotation clock](https://github.com/eliottcassidy2000/math/commit/33943ac613bf3101eb1ff0483f1d973ac839ec52), [true reserve gates translation](https://github.com/eliottcassidy2000/translations/commit/eab59c55de1d3e9aa5f5f0674c42485799c2384d): phase alone is not physical existence; this proof closes only the named concrete mechanical grammar.
- [First five ballot collisions](https://github.com/eliottcassidy2000/math/commit/80e791b631f7de2ade6bd8dee34d37a9e5a03654): broader first-crossing words remain outside the one-cut bank.
