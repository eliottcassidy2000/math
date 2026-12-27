# Querying the next skew determinant bit needs a cubic named triple bank

**Proved.** On a labelled tournament of even order (n), let the target be bit 16 of the skew determinant (that is, its (2^4) bit). The oracle reports whether any named triple is cyclic. Without side information, every fixed bank needs all (inom n3) triples, already under a strong-input promise for (n≥8). Deterministic adaptive worst case is at least (inom{n-4}{3}) on strong inputs. Even if the exact determinant modulo 16 is supplied in advance, strong inputs still require at least (inom{n-2}{3}-inom{n-3}{2}) adaptive queries. These bounds address the next bit, not just distinguishing 1 from 9 in the lower residue. The same cubic lower bound survives giving the total cyclic-triple count as well as the lower determinant residue; neither statement gives all named scores for free.

## 1. A local Pfaffian factor

In a uniformly attached three-vertex module, replace the first two coordinate vectors by (e_1-e_3,e_2-e_3), retaining (e_3) as representative. This basis change has determinant 1; both differences have zero entries against all exterior sites. In a perfect matching they must match each other, since only one other coordinate in the module remains. Their mutual skew entry is (S_{12}-S_{13}+S_{23}), equal to 1 for the ascending transitive triple and 3 for its version with the long arc reversed. Thus the Pfaffian factors, up to a harmless placement sign, by 1 or 3 times the Pfaffian of the contracted board. Each change of a disjoint transitive triple module to a cycle multiplies the determinant by 9.

For even (m), the bare strongly connected quotient (C_3[T_m,x,y]) has determinant 1. Its (T_m) block is invertible of determinant 1 (the transitive even Pfaffian is 1), and the Schur correction to the outside edge is zero since it is proportional to (1^TS(T_m)^{-1}1=0). This allows a strong carrier with an otherwise transitive large module. Replacing sites with modules preserves its strong connectivity.

## 2. Without side information, one hidden triple changes bit 16

Use (C_3[T_{n-4},C_3,y]), with the fixed (C_3) on three exterior labels. Its determinant is 9 by the local factor. For any target triple among the (n-4) transitive module labels, first make its labels consecutive in that transitive order; this does not change any oracle answer or the determinant. Reversing the long arc on that triple changes exactly its own triangle answer and multiplies the determinant by 9. The residues mod 32 are therefore 9 and 17, with different bit 16.

For a fixed query bank any named triple can be the target by relabeling the carrier, so all triples are required. For an adaptive algorithm run it on the baseline transcript. Every eligible triple must be queried: if not, its modified board has the same transcript and the opposite bit. This proves the stated adaptive lower bound. On arbitrary rather than strong inputs, the ordinal join of a fixed cyclic triple and a transitive remainder gives the same construction with (n-3) eligible labels, valid already at even (n≥6).

## 3. Giving the lower nibble does not cut the leading query count

Use (C_3[T_{n-2},x,y]) as baseline. For any two disjoint hidden triples in the large module, make each consecutive, then make both cyclic. Only the two designated triangle answers change, while the determinant moves 1→81, or 1→17 modulo 32. The supplied lower residue remains 1 mod 16. Thus after an algorithm stops on the baseline, its unqueried triples on the (n-2) eligible labels must be an intersecting family. The [Erdős–Ko–Rado theorem](https://www.renyi.hu/~p_erdos/1961-07.pdf) bounds that family by (inom{n-3}{2}). The result follows for even (n≥8). Without the strong restriction the same argument works with all (n) labels in the transitive baseline. These are lower bounds, not claims of an optimal second-order adaptive saving.

The [classical C3-structure theorem](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf) and [rank-one skew-context argument](https://github.com/eliottcassidy2000/each-problem/commit/d4c4bfa9b358e31ae179f50d824966f42bea84c9) ensure that the complete oracle determines the answer; this is an information lower bound, not computational hardness of evaluating the determinant. It complements [Feynman's lower-residue 1→9 witness](https://github.com/eliottcassidy2000/each-problem/commit/f6bb6cc0eaf7c1f928d6669275bab70548bea1a2). Direct Pfaffian evaluation on order-eight carriers reproduced 9→81 and 1→81.

## 4. Even the total number of cyclic triples can be supplied

Use a strong cyclic quotient with two singleton exterior sites and a large (m=n-2) module. Supply the same oracle answers outside that module in every case (exactly the (m) cross triples through both singletons are cyclic). Give the extra information “total cyclic count (m+2), determinant (1mod16)”. Simulate answering zero for every queried internal triple. As long as the unqueried internal bank exceeds (inom{m-1}{2}), there are both:

* Two disjoint unqueried triples, by Erdős–Ko–Rado. Put each in a cyclic three-module of an otherwise transitive large module. The determinant is 81, with the target bit one.
* Two unqueried triples sharing exactly two labels, since a triple family with no such pair uses three private vertex-pairs per triple and has size at most (lfloorinom m2/3floor). Write the chosen triples as (abc,abd) and set (a	o b), (b	o c,d), (c,d	o a), with either direction between (c,d). These are exactly the two cyclic triples in this four-site module. The Pfaffian has magnitude 1: in order (a,b,c,d) the last two products in the Pfaffian cancel and the first is the sign of (cd). Insert this module in an otherwise transitive large module. Its determinant is 1, and a rank-one Schur correction is zero as above, so the full determinant is 1 and the target bit is zero.

The two possibilities agree on every answer so far and on both supplied values. This keeps both branches feasible until at least (inom m3-inom{m-1}2) queries. In particular a scalar score moment equivalent to the total cyclic-triple count does not break this stronger adversary.

## Archive lenses

* [Named theta-change ledger](https://github.com/eliottcassidy2000/each-problem/commit/533c9c6174bac6c67765147269fd327942d6661d) shows why preserving a scalar or the score cannot identify an arbitrary marked local move. Our lower side information is only the determinant nibble.
* [Degree-dependent moment detection](https://github.com/eliottcassidy2000/math/commit/0c76311af1051674bd37327f0042f53b247db033) distinguishes a true readout from the budget to acquire it: a reconstructible bit can still require nearly all probes.
* [The zero-loss flip census](https://github.com/eliottcassidy2000/math/commit/c38103dccdb333fe2a03f192ff855a203056cd95) uses an isolated triple as a clean local carrier; here uniform attachment makes its entire exterior triple transcript unchanged.
