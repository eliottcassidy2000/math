# All Paley fields forbid non-singleton tight cuts; an explicit odd-shore deficit

Ordered session 160/223; pinned crypto-notes manifest directory 000119 (manifest only). Independent finite-field tournament proof extending the DRT area inequality 104, its dyadic saturation in 106–107, and earlier Paley elliptic/field charts.

Let q≡3 mod4 be any odd prime power. In Paley(F_q), S_xy=χ(y-x), quadratic character. For an oriented cut A→B with sizes a,b, outside U size k=q-a-b, DRT skew-area inequality gives δ=k-ab>=0.

**Theorem 1.** There are no tight cuts with a,b>1 in any Paley tournament, over ANY prime-power field. Thus the only equality cuts are full singleton source/sink cuts. This upgrades 104's bounded q127 search to an all-order theorem and contrasts with 106's doubled DRTs.

Proof: at tight equality 104 gives S1_A(x)=1 for x∈U, zero for x∈A and -a on B. Over F_q, the signed sum S1_A(x) is represented by the polynomial
F_A(X)=sum_{u∈A}(u-X)^((q-1)/2),
using Euler's criterion (the character values 0,±1 map into the prime subfield). Thus F_A-1 has at least k=ab roots. But if a,b>1 then ab>(q-1)/2, since q=ab+a+b and (a-1)(b-1)>0. This exceeds the polynomial degree, and F_A-1 is not identically zero because it is -1 on A under tight equality. Contradiction.

## Theorem 2: explicit distance from equality
If a>1 is odd, then
δ >= 2(b-1).
If b>1 is odd, also δ>=2(a-1). In particular for odd a,b>=3 the generic DRT bound is strengthened to k>=ab+2max(a-1,b-1).

Proof for odd a. Write s_x=(S1_A)(x) on U. Since S1=0 and the signed sum over A itself vanishes, sum_U s_x=ab=k-δ. The skew Gram norm gives ||S1_A||²=a(q-a), and on B the values are -a. Hence
sum_U(s_x²-1) <= a(q-a)-a²b-k = (a-1)δ
(the omitted internal A norm is nonnegative). Therefore
sum_U(s_x-1)² <= (a+1)δ.
All s_x are odd, so each x with s_x≠1 contributes >=4. At least k-(a+1)δ/4 outside vertices have exact signed sum +1 and are roots of F_A-1 over the field. This polynomial is never identically zero for a nontrivial cut: if characteristic does not divide a, its leading coefficient is nonzero; if it does divide a, its value on B is -1 after subtracting1. Hence
k-(a+1)δ/4 <= (q-1)/2.
Use q=ab+a+b+δ to simplify to
2(a-1)(b-1) <= (a-1)δ,
and divide by a-1. The other shore follows by reversal (or the analogous polynomial for -S1_B). This is a deterministic uniform polynomial obstruction, independent of any character-sum heuristic or Hasse estimate.

Three historical roots: Paley27/127 field versus cyclic charts, Gilbreath cutoff requiring a deterministic nonvanishing witness rather than random signs, and the degree-two/degree-three Moore distinction encoded by tight cut products. This proves a clean separation of whole families that have identical pairwise Gram; it does not assert Paley solves a global conjecture.
