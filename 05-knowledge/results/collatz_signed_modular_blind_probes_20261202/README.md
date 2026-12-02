# Signed Collatz shadows: what one modular probe can and cannot recover

This combines the [two signed sheets](../collatz_mod6_20260922_w6_tao_minus_sheet_ladder.md), the [odd multiplication-table and sign work](../moore_signed_prime_involutions_20261129/README.md), and the [one-bit entropy recovery at six sites](../tournament_entropy_six_probe_panels_20261202/README.md). The conclusion is an exact finite reconstruction theorem, not a stopping-time result.

## 1. There are two different ways to glue the signs

Use the shortcut convention \(T_\epsilon(x)=x/2\) for even \(x\) and \(T_\epsilon(x)=(3x+\epsilon)/2\) for odd \(x\), \(\epsilon=\pm1\), with 0 fixed. Negation gives the exact identity \(T_\epsilon(-x)=-T_{-\epsilon}(x)\). Therefore:

* \(T_+\) on both signed halves gives \(T_+\) on positive magnitudes and \(T_-\) on negative magnitudes. It contains the negative cycles through \(-1,-5,-17\), corresponding to the positive \(T_-\) cycles of periods \(1,3,11\).
* The proposed glue, \(T_+\) on the positives and \(T_-\) on the negatives, gives \(T_+\) on **both** magnitude sheets. The three \(T_-\) cycles are not present at either sign in this glue. This is because the rule has changed, not because they have crossed or been hidden at 0. Nonzero integer orbits never cross 0 on any of these glues.
* The opposite glue uses \(T_-\) on both magnitude sheets, so it has those three cycles at both signs.

The three are verified examples; no completeness of cycle lists or Collatz convergence is used. Hereafter \(\epsilon\) is fixed along an orbit.

## 2. The exact size of an odd-modulus fibre

Modulo an odd \(m\ge3\), halving is multiplication by \(2^{-1}\) in the multiplication table. Given only \(r=x\bmod m\), parity is not known, so the two candidate successors are
\[
    f_0(r)=r/2,\qquad f_1(r)=(3r+\epsilon)/2 .
\]
They coincide at precisely one residue \(r_\epsilon=-\epsilon/2\). At every other residue, the next residue identifies the branch. Thus for a legal observed itinerary \(r_0,\ldots,r_k\) define
\[
              b=\#\{0\le j<k:r_j=r_\epsilon\}.
\]
**Exactly \(2^b\) classes modulo \(2^k m\) produce this itinerary.** Moreover \(b\) independent binary answers are necessary and sufficient to choose the class. At a blind step both branch choices remain legal regardless of later observed residues. At all other steps there is one choice. To see that these choices have no hidden compatibility condition, every parity word of length \(k\) gives exactly one residue class modulo \(2^k\): replacing a lift \(x\) by \(x+2^j\) preserves its first \(j\) branches and changes its \(j\)-th successor by the odd integer \(3^a\), where \(a\) counts odd steps before \(j\). This proves uniqueness and existence by induction, and CRT imposes \(x\equiv r_0\bmod m\). This is the finite parity-vector mechanism behind the [Bernstein–Lagarias conjugacy](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/3x-1-conjugacy-map/6975BB4A8C46CF6842217043AAF9EC13), here restricted to one observed odd itinerary.

An even modulus \(2^a m\) instead supplies the first \(a\) parity bits directly: the branch can be chosen and the next residue computed modulo \(2^{a-1}m\), but division spends one binary place. Hence an odd table supplies invertible halving but forgets parity, whereas an even table supplies parity at a shrinking precision. Split/inert classes modulo 4 are not the same distinction: \(m=3,5\) have opposite classes but both have blind returns of length two.

If the sign itself is unknown, any observed step **not** compatible with halving reveals the sign, because the two odd images differ by 1 modulo \(m\). If every step is halving-compatible, both global signs survive, although some actual steps can still be odd at a blind residue. The two-sheet fibre then has \(2^{b_+}+2^{b_-}\) elements as pairs (sign, lift). Querying the sign and then the blind bits achieves the optimal worst-case number \(\max(b_+,b_-)+1\) of arbitrary binary answers.

Example: modulo 3 the four-step transcript \(1,2,1,2,1\) has two blind steps on each sheet. Its lifts modulo \(48=3\cdot16\) are
\[
 T_+:1,4,16,37;\qquad T_-:16,22,40,46.
\]
The all-even lift 16 appears on both sheets. The smaller odd-modulus transcript cannot resolve either sign; the extra 2-adic digits do resolve the branches for each sign. This recasts the old mod-48 theme as a precise inverse rather than a shortcut to absolute convergence.

## 3. A sharp clock for when a probe can be needed

After a blind step the residue is \(-\epsilon/4\), never itself blind. The first possible return costs two steps precisely at \(m=3\) (the intervening branch is even) or \(m=5\) (odd): the next candidates are \(-\epsilon/8,\epsilon/8\), and comparison with \(-\epsilon/2\) gives the two divisibility tests. Define \(\ell_m\) as the shortest nonempty return from \(r_\epsilon\) in the two-arrow residue graph. It is the same for both signs by negation and is finite because all-even branches are available, with return length \(\operatorname{ord}_m(2)\). In \(k\) transitions the maximum possible \(b\) is exactly \(\lceil k/\ell_m\rceil\): start on the blind residue and repeat a shortest return; no itinerary can fit the visits more closely. The replay checks e.g. \(\ell_7=3,\ell_{11}=5,\ell_{37}=5\). Thus a multiplicative-order clock is an upper bound, but need not be the real mixed clock; 37 is an especially clear example compared with the [36-step purely affine phase archive](../divisor36_collatz_cubic_lift_20261129/README.md).

If a candidate return word has length \(\ell\) and \(a\) odd letters, write its projective affine action as \(r\mapsto(3^a r+\epsilon c)/2^\ell\). The integer \(c\) starts at 0; an even letter leaves it unchanged, and an odd letter at depth \(i\) sends it to \(3c+2^i\). Then \(0\le c\le3^\ell-2^\ell\), and return requires
\[
                 m\mid 2c+2^\ell-3^a .
\]
This integer is odd and nonzero and has absolute value less than \(2\cdot3^\ell\). In particular \(\ell_m>\log_3(m/2)\). Larger odd moduli enforce a logarithmic minimum separation between potentially hidden decisions. If \(\gcd(m,3)=1\) and the start is uniform modulo \(2^k m\), the parity word is uniform independently of \(r_0\) by CRT, and both residue maps are permutations. Each time is therefore blind with probability \(1/m\). The conditional parity entropy given the whole residue itinerary, averaged over itineraries, is exactly \(k/m\) bits.

## 4. The six-vertex analogy has an exact boundary

The [six-vertex entropy census](../tournament_entropy_six_probe_panels_20261202/README.md) found that a complete baseline site-cut table leaves at most two labelled cyclic-triple records. One choice of induced triple separates them. A Collatz itinerary with \(b=1\) has exactly the same two-record structure: the next-residue test tells where to read, and the initial parity at that step tells which record is real. No other bits need be measured. More than one blind event gives a product of independent choices, not one bigger two-record ambiguity. In particular the mod-48 example needs two bits on a known sign sheet, not one.

One literal way to visualize the lost bits is to label a six-site block of the equal-entropy 27/33 pair by each blind choice, probing its triple \(\{0,1,2\}\) only when needed. The bits prescribe the separate blocks; their ordered join multiplies the heights and remembers only how many 33s occurred, not their order. As with the residue problem, choosing the right observable matters. This encoding does not make tournament entropy a physical measurement of an unknown Collatz integer, and recovering a congruence class is not the same as proving that unbounded integer trajectories converge.
