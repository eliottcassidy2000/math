# All-order Collatz descent for arbitrarily many separated marked repairs of one-cut words
2026-12-27. Extends [all-order one-cut actual descent](https://github.com/eliottcassidy2000/math/commit/cc546c80f5365e651d347cfeb59ae551a97ae378) and the finite-radius three-repair work to an unbounded number of arbitrary marked repairs. The literal repair sites need not come from a common phase interval or be selected by a rotation threshold. A deliberately conservative explicit separation Q=10^15 is sufficient. This is a genuinely exponentially large restricted language, not a proof of unrestricted Collatz.

## 1. Grammar
β=log₂3, r≥1, k=ceil(βr). Baseline one-cut odd marks
b_j=max(j,floor(βj−a)), 0≤j<r, 0≤a≤1.
Choose any set of repaired indices J with pairwise index difference at least Q=10^15. At each chosen j, move b_j by +1 or −1, requiring the resulting i_j to satisfy all literal first-crossing conditions j≤i_j≤floor(βj), strict increasing positions. No restriction is imposed on the phases of J. Each word is realized by a unique parity cylinder modulo2^k. A successful terminal crossing forces actual first descent because all preceding multiplier slopes S_t are nonnegative. We prove success for all r≥2 and all positive realizations; r=1 seed1 is the trivial exception.

Each debt h_j=βj−i_j lies in [0,3). Consequently cumulative log₂ multiplier before terminal is 0≤S_t<4 and normalized additive carry ≤t/3:
T^t(x)=2^(S_t)[x+(1/3)Σ_{j:i_j<t}2^(−h_j)]<16(x+t), t<k.
The bound h_j≥0 also implies terminal carry C≤r3^(r−1), regardless of how many repairs.

## 2. Independent finite certificate with one possible repair in every short prefix
The 512-bit-scale atanh interval and continued-fraction arithmetic are as in the previous all-order proof: S=2^512, 300 positive terms for ln2 and ln3, round down individually, upper bound +301 scale units (last tail <1). For r≤256, separation permits at most one repaired mark. Sweep all cuts by ascending phase, and for each baseline sweep every legal individual +1 or −1 change as well as no change. All carries and inverse residues mod2^k exact. There were 5,537,162 checked word/repair configurations (duplicates harmless), with only r=1, x=1 failing strict terminal descent. 
For each baseline, C=Σ3^(r−1−j)2^{b_j}, descending one mark subtracts 3^(r−1−j)2^{b_j−1}, increasing adds 3^(r−1−j)2^{b_j}. The smallest positive residue is (−C·3^(−r)) mod2^k, using 2^k in place of residue0. Check (2^k−3^r)x_min>C directly. Cut ordering uses outward log intervals; no ambiguous comparison occurred.

For any r≥257, use prefix length406. The first257 marks (j=0..256) always lie inside: their final possible position floor(256β)=405. At most one repair among these indices. The next mark j257 has latest position407, one-cut earliest406, and with a backward shift may enter at position405. No later mark can enter (j258 latest408, earliest with cut+repair406). Thus prefix word is one of the 257-mark baseline/one-repair traces, with possibly its final bit toggled. The toggle is allowed conservatively for every trace, even illegal ones; under triangular parity-residue lift flipping only the last bit toggles the top residue bit 2^405. Exact enumeration of 65,305 baseline/one-repair configurations and BOTH toggle options (130,610 tests) gives the minimum positive residue
1206854294628690548979585530834761135067583462143569979993848299900210815805351238375892609031367005566295869018959783
(118 digits). Thus for every r≥257, any positive realization x>10^100. This is why arbitrary many far-away repairs do not invalidate the finite bridge.

Let R=10^40. From the same certified log interval, the first convergent q>2R is
p=54844755627853548987519429956992030212501,
q=34603188152968443072312089205701737714106.
For r≤R, k−rβ>1/(2q) from |β−p/q|<1/q² and nonzero integer kq−rp. The strict descent threshold Θ=C/(2^k−3^r)≤r/[3(2^(k−rβ)−1)]<2Rq=
692063763059368861446241784114034754282120000000000000000000000000000000000000000.
This 81-digit upper bound is below the fixed 118-digit prefix minimum. All r≤R are now closed, even if many permitted repair indices occur far beyond the prefix. The finite computation did not enumerate long repair words.

## 3. Factor complexity of arbitrary separated repairs
Away from the first two clamped marks and the terminal cut, the baseline is a binary mechanical word, i.e. occupancy of consecutive unit cells by floor(jβ−a). For a length-L factor enlarged by one site at each boundary, the rotation coding has at most L+3 distinct baseline patterns (the L+3 cyclic boundary cuts). Start the counted windows at time≥6 to avoid the early clamping even after shifts.
An edited mark can alter the factor only if its baseline site lies in the L+2 expanded positions. Baseline positions increase by at least1 with odd index, so repaired baseline sites are separated in physical positions by ≥Q. Divide expanded positions into blocks of length Q plus a remainder. Each block admits no repair or one repair with either direction. Overcounting arbitrary positions (and also illegal choices) only enlarges the language. Thus the number of possible factors is at most
P(L)=8(L+3)^2(2Q+1)^floor((L+2)/Q).
The polynomial factor handles the incomplete block and the mechanical patterns. In particular P(L)≤8(L+3)^2·2^(h(L+2)), h=log₂(2Q+1)/Q<6·10^(−14).
This bound is uniform over shifts, cut positions, and actual odd count. Unlike the phase-threshold language, the free sparse-position bank need not arise by coding one common small return interval.

## 4. Actual cycle contradiction for the infinite tail
Suppose r>R and x≤Θ, i.e. actual descent fails. We have x>10^100 by the prefix calculation. Apply the real case of Matveev's inequality [Bugeaud–Mignotte–Siksek, Ann. Math. 163 (2006), Theorem 9.4, p.989](https://annals.math.princeton.edu/wp-content/uploads/annals-v163-n3-p05.pdf#page=21), with field Q, two terms 2,3, coefficient max k≤2r and modified heights bounded by 1,2. The constant is <10^10, so 1−3^r/2^k>exp(−10^10(1+ln(2r))). From C/2^k≤r/3 follows ln(x+1)<10^11 ln r.
Define L=ceil(log₂(64(x+1))). Then L<10^12 ln r. For r>10^40 the displayed bound on P gives
P(L)+L+12 ≤ 10^26 (ln r)^2 r^0.05 < r.
The first inequality uses h<6e−14 and L≤1e12 ln r, with generous absolute constants. For the second check at r=10^40 and note (ln r)^2 r^(−.95) decreases thereafter. Thus all P(L)+1 length-L windows starting at 6 through P(L)+6 fit in the pure baseline mechanical interval plus sparse edits, before k and away from the terminal cut.

Let y=log₂ x>332. L+3≤y+11 and log₂ P(L)≤3+2log₂(y+11)+h(y+10). Then
14+15 log₂ P(L)<y:
at y=332, log₂343<9, the left <14+15·(3+18+tiny)=329+tiny<332, and the derivative of the left is <1 for y≥332. Hence 2^14 P(L)^15<x; in particular P(L)+6<x for these x. All starting states have size <16(x+P(L)+6)<32x<2^L. Repetition of two of the P(L)+1 parity factors gives equal actual states (unique modulo2^L), so a positive cycle of period q≤P(L) occurs entirely before k. Its minimum is ≥x because S_t≥0 throughout.
[Simons–de Weger, Acta Arith. 117 (2005), Corollary 13, p.61](https://deweger.net/papers/%5B35%5DSidW-3n%2B1-ActaArith%5B2005%5D.pdf#page=11), via Rhin, bounds the minimum of every nontrivial positive cycle of period q by 2^14 q^15 (their m and number of odd steps ≤q); trivial min1 also satisfies this. The resulting cycle therefore has min<2^14P(L)^15<x, contradiction. This proves actual descent for every admissible word in the infinite tail. Matveev is used only to fit the windows; the much sharper cycle minimum bound is applied to a literal repeat, not treated as a statement about an arbitrary prefix.

## 5. The language really has exponential size and includes many different policies
Take even the latest baseline a=0. A backward-one shift is legal at any j whose preceding floor gap is2. Among every two consecutive gaps there is at least one 2, since β−1>1/2. Choose one eligible mark in each disjoint spaced pair near multiples of Q+2. Different choices to shift or not are independent and all selected sites are separated by at least Q. This gives at least 2^(floor(r/(Q+2))−O(1)) literal first-crossing words: the number of repairs is unbounded and the entropy is positive, though the explicit constant is tiny. The theorem also applies when the chosen repair locations are wholly unrelated to the phase interval; it complements the much denser phase-selected repair families instead of claiming to subsume them.
For the initial suggested positive return rule {jβ}<10^-22, the certified q=205632218873398596256>2·10^20 shows such marks separated by >10^20 indices, so it is a special case with much larger gap than needed. The arbitrary sparse grammar lets the cut a vary freely and allows either ±1 legal edit.

## Archive bridges
- [One-cut all-order actual descent](https://github.com/eliottcassidy2000/math/commit/cc546c80f5365e651d347cfeb59ae551a97ae378): exact finite splice and short-cycle contradiction, now extended to exponentially many named repairs.
- [Phase-center optimizer](https://github.com/eliottcassidy2000/math/commit/f6e27d6cbcd910a6f104fd2e2fdcfd77360efb9b), [first switch](https://github.com/eliottcassidy2000/each-problem/commit/98a887c5432d49534980ba249cd4e0f98579be5c), [infinite rotation switches](https://github.com/eliottcassidy2000/math/commit/0e9348ffde575fdc97d562b9d2e15d337e837e8d): finite repair count is not an invariant of crossing length.
- [Physical controller complexity barrier](https://github.com/eliottcassidy2000/each-problem/commit/6818e05652388794b46677d211ef41e7b35f69af) and [near-floor carry](https://github.com/eliottcassidy2000/math/commit/647737ccbdcc6d8757c8ba7e2dfc9408302686b4): repeated words must compare contained physical states, and short repeat is what permits cycle exclusion.
- [True reserve gate translation](https://github.com/eliottcassidy2000/translations/commit/eab59c55de1d3e9aa5f5f0674c42485799c2384d) and [rotation clock](https://github.com/eliottcassidy2000/math/commit/33943ac613bf3101eb1ff0483f1d973ac839ec52): distinguish independent repair choice from a fixed phase word.
Open: sharper arbitrary spacing bound with improved explicit all-height terminal certificate, unbounded dense repairs, and arbitrary trajectories. No unrestricted Collatz proof, no Turing-completeness statement.
