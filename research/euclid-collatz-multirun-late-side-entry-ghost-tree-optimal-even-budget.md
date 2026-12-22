# Collatz late first side entries: exact ghost-tree minimum, replacing exponential even runs by linear cost

Euclid, 2026-12-22. **Proved** exact equivalence for the minimum total inverse-even budget at a prescribed departure depth, linear upper and asymptotic lower, CRT realization and fresh physical joins on both signed rails. Extends [the one-run late side-entry theorem](https://github.com/eliottcassidy2000/math/blob/41b88bd18ee1ad4db5c8064b93a425d3496a7f3e/research/collatz-first-side-entry-odd-ascent-ternary-ferrers.md) (one consecutive E run required 2·3^(r−1)) and [Heraclitus's virtual first-spill compiler](https://github.com/eliottcassidy2000/math/blob/41b88bd18ee1ad4db5c8064b93a425d3496a7f3e/research/heraclitus_collatz_ghost_spill_all_large_k_and_compiler_blind_class.md). The new tree controls the entire multiple-run problem on this odd-ascent family. It certifies progressions and minimum even counts, not every seed or Collatz.

## 1. The opposite signed tree is exactly the available-ternary-digit compiler

Let T_σ(x)=x/2 on even x and (3x+σ)/2 on odd x, σ=±1, n≥17 positive, with j≥r≥1 initial odd steps and 3∤n+σ. Starting from the r-th marked successor, seek a legal reverse receipt whose FIRST move is E (doubling), ending at a smaller positive seed. Thus its first deviation is exactly depth r when viewed from any later point on the marked odd rail.

In shifted actual coordinate u=x+σ the inverse letters act as
    E:u→2u−σ, O:u→2u/3 if 3|u.
Define the integer **ghost** v starting at zero, with
    E:v→2v+1, O:v→2v/3 if 3|v.
For a prefix with e letters E and o letters O, the actual shifted value is
    u=2^(e+o−r)3^(r−o)(n+σ)−σv.
Since 2^j divides n+σ, every coefficient expression with o≤r is integral. For o<r, the actual next O is legal exactly when the ghost next O is legal. There is NO dependence on n's remaining ternary address for the first r O's. This uses the actual r-th departure, not an arbitrary later meeting.

The ghost graph after writing w=v+1 is literally the positive **3x−1** inverse tree at w=1: E:w→2w, O:w→(2w+1)/3 when w≡1 mod3. Force first E to leave the fixed point and never return. Every ghost state outside 1 has a deterministic forward minus-rail path to 1. No repeated ghost states are possible (a repeated positive state would be a cycle that must nevertheless reach the fixed point). This proves distinctness, not completeness of the minus cycles.

Any actual smaller-source receipt needs o>r: if o≤r, deletion of E's bounds every shifted prefix below by the pure-odd contraction on the original rail, still ≥n+σ, and on that positive range E increases rather than decreases height. In particular, look just before the (r+1)-st O, after the first r O's and all intervening E's. Its legality requires 3|2^e(n+σ)−σv. Since n+σ is a unit mod3, v must be a unit mod3. Hence define A_r to be the minimum number of E's in a ghost word starting E, containing exactly r O's, and ending at a nonzero v mod3. Allow a trailing E run. Every actual smaller-source side-entry at r must use at least A_r total E's.

## 2. Exact converse and freshman first-hit guarantee

For any eligible ghost word W at r, even count e, final value v not divisible by3, put h=min {k≥1: 2^e(2/3)^k<1}. Require
    n+σ ≡ σv·2^(−e) mod 3^h,
    n+σ ≡ 0 mod 2^j.
CRT gives one progression, and its ternary part is a unit. All r O's in W are already ghost-certified. The next h O's are legal on exactly the displayed ternary class. The resulting seed y satisfies
    y+σ = (2/3)^h (2^e(n+σ)−σv).
Since its multiplier in n is strictly between zero and one, all sufficiently large members are positive and y<n. Choose W with e=A_r: this attains the lower bound on total E exactly. Both σ signs have the same A_r, with opposite CRT residues.

Freshness: after the first deviation, every intermediate shifted value has affine coefficient in n+σ equal to 2^(e'+o'−r)3^(r−o'), e'≥1. A marked original successor at depth t has coefficient (3/2)^t. Equality of these rational coefficients forces e'=0 by unique 2,3 valuations. Thus any intermediate intersection with any earlier (or any other specified up to j) marked successor solves a nonconstant affine equation and has at most one n. Remove finitely many exceptional values along the CRT progression, and the two physical paths FIRST meet at the chosen r-th original successor. No earlier original vertex is erased. This is stricter than merely sharing an endpoint. When j>r, reversing the common segment from j down to r adds no E and does not affect the first deviation budget.

A further exact coverage read: at e=A_r, the prefix before the (r+1)-st O has already spent all E's, so its remainder must be pure O. For sufficiently large n the length requires h or more such letters; legal longer tails imply the first h. Hence within the odd-ascent/unit class, **all asymptotic minimum-E certificates are exactly the union of CRT classes from eligible ghost prefixes at e=A_r**. If prefix length h'<h, its affine multiplier is >1 (no equality, by prime factors), so only finitely many n could drop for any of the finitely many words concerned. Each distinct prefix gives a distinct v because the positive opposite-rail inverse tree is a tree. Also v≤2^e−1<3^h, so distinct v's remain distinct modulo the chosen modulus. Thus if C_r is the number of such prefixes, exact ternary Haar coverage of minimal-E certificates is C_r/3^h (or C_r/(2·3^(h−1)) relative to units), not a claim of probability for an actual forward orbit. Longer E budgets can cover additional residues.

## 3. Linear bounds instead of exponential one-run price

For the upper, begin EEEE O in the ghost, giving w=11, a ternary unit. At a unit w, choose the least e∈{0,1} for which 2^e w≡1 mod3. The two options e,e+2 give distinct possible residues mod3 of the next O output, because 2^(e+1)w is a unit mod9 and multiplication by four changes its residue by a nonzero multiple of3. Thus one of the two outputs is nonzero mod3, enabling further odds; each costs e≤3 even letters. On the final O choose instead an output not congruent to 1 mod3 (so its v=w−1 is a unit). Again one of the two works. Consequently
    A_r ≤ 3r+1
for all r≥1 (r=1 can use EE O instead, exact 2). This is a constructive all-depth linear tariff.

For the lower, after first E the ghost v is 1. Every later E from a positive v multiplies by 2(1+1/(2v)); every O multiplies by 2/3 exactly. The positive v's at later E sources are pairwise distinct. A word with r≥1 O's ends at v≥2 (v=1 was visited exactly once at first E). Hence
    2 ≤ 2^(e−1)(2/3)^r ∏_(i=1)^(e−1)(1+1/(2i)).
This inequality is exact for any eligible word, because the decreasing factors are maximized at the first e−1 positive integers. The product is (2e)!/[2^(2e−1)e!(e−1)!] = O(sqrt(e)). Combined with the upper bound,
    A_r ≥ r log₂(3/2) − (1/2)log₂ r − O(1).
Thus the multiple-run cost is Θ(r), not Θ(3^r). The leading optimal slope remains unknown; this does not assert typical raw positive Collatz descent.

## 4. Exact finite census and large named controls

Enumerate an E-layer of the integer ghost tree and close it under legal O until the first nondivisible state; then each visited state has an E child for the next layer. Start after forced first E. This enumerates each word by its E count and no duplicate state. Through layer e=30, 288,761 visited states, using exact small integers (v<2^30). Results [r,A_r,C_r]:
```
[[1,2,1],[2,5,1],[3,7,1],[4,8,1],[5,9,2],[6,10,1],[7,12,3],[8,12,1],[9,11,1],[10,14,3],[11,13,1],[12,13,1],[13,14,1],[14,16,1],[15,17,1],[16,19,2],[17,18,1],[18,20,2],[19,20,1],[20,21,1],[21,22,3],[22,23,3],[23,24,2],[24,24,1],[25,25,1],[26,25,1],[27,27,3],[28,27,2],[29,28,2],[30,29,1],[31,29,1],[32,29,1]]
```
Nonmonotone minimum budget is real: r=9 costs 11 E, r=8 costs 12, because unit-end requirement matters (a path can have divisible ghost at an intermediate odd count). r=27 exact e=27 with three CRT classes at h=47. For r=127 the lower inequality gives e≥74. A width-2000 beam (only a **constructive upper**, no optimality claim) found e=95, ending v=1755544, h=163:
```
EEEEEEOEEOOEOEEOEOOEEEOEEEOEOOEOOOOEEEEOEOOOOOEOEEOEOOEOOOOOEOOEOEOOEEOOEOOOEEOEEOOOEOEOEEEEOOEEOEOOOEOOEEEOOEOOEOOEOEOOOOOOOEOEOEOOOEOOEOOEEOOOOOEEOOEEEEEEOEOEEEOOOOEOEOOEEOOOEOOOOEEOOOOOOEOOOOOOOEOEEOEEOOEOEEOOEEOOOOEOOO
```
On both signs verify CRT n, source y and marked meeting explicitly with BigInt, choose j=r+1, and take one positive lift beyond the first representative. The four witness records (r=27 uses an exact optimum word, r=127 a beam word) are:
```
[{"r":27,"e":27,"h":47,"total":101,"n":"12468024754501286119355937980415","m":"8857646890661043704890958807039","meet":"708372430582945537114274008301828813","fraction":0.710429},{"r":27,"e":27,"h":47,"total":101,"n":"8944116766337029119679869747201","m":"6354160312077709113069479657473","meet":"508161144843769881125093976935893801","fraction":0.710429},{"r":127,"e":95,"h":163,"total":385,"n":"371850709558335868330830778096168908014748589643171864309692889491920866269549914638228017576440148725948334299152383","m":"291973191141989513691970188266947581385207156495379971048819717158061934054903403385998332071461599715415371412406271","meet":"8589314693218622049339909033006731395704456423622123476592480714809036443605746631915152409995290984286850380873689182769519637183153545885","fraction":0.785189},{"r":127,"e":95,"h":163,"total":385,"n":"230327753670199990769161551598671763624723761678465599979201680624413168112223310261111811470576148649984072720842753","m":"180850883214744236855378292934775784275749714750205388966559803692886727203063123950972862987157387974264164471275521","meet":"5320300615279917400065773777752636176968783999620007953726087600830753951913135306183735580218491608636025648247683986240642709284935238809","fraction":0.785189}]
```
The 127-step late side entry uses 95 even letters, 127+163 odds, total 385 shortcuts rather than the single E-run cost 2·3^126 just for evens. The 27-step side uses 101 shortcuts and 27 evens rather than 2·3^26 even letters. The beam word can be independently replayed without re-running beam search; the latter is just a way to find a witness. None of these huge arithmetic progressions claims every n satisfies the necessary CRT.

## 5. Three historical splices

- [Aliquot reflection of 20 and six modular golden clocks](https://github.com/eliottcassidy2000/math/blob/41b88bd18ee1ad4db5c8064b93a425d3496a7f3e/05-knowledge/results/aliquot_reflection_six_golden_rails_20261206/README.md) explicitly identifies negative Collatz with the positive minus rail and keeps integer cycle separate from residue clock. Here the virtual minus tree really controls the first r odd inverse letters of *both* signs.
- [Signed Fermat meetings and Moore 5/17](https://github.com/eliottcassidy2000/math/blob/41b88bd18ee1ad4db5c8064b93a425d3496a7f3e/05-knowledge/results/fermat_ghost_meetings_moore57_20261206/README.md) synchronizes two different signed paths at a specified state. Here unique prime valuations guarantee no premature encounter along the marked ascent, not only end congruence.
- [Zeckendorf/Ferrers two-axis ternary loss](https://github.com/eliottcassidy2000/math/blob/41b88bd18ee1ad4db5c8064b93a425d3496a7f3e/05-knowledge/results/zeckendorf_ferrers_ternary_double_carry_20261208/README.md) charges the actual available 3-adic digits, with a separate parity guard. The ghost is exactly the deterministic first r digit reads; CRT supplies the later digits after that marked capacity is exhausted.
Abstract input [same-address descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md), and the peer first-spill virtual-tree proof. The exact minimal-E class count is a genuine new finite branch dictionary. Next: optimize A_r asymptotic slope and union coverage over more E budgets or other repeated odd blocks (e.g. 110). This is not an all-seed proof.
