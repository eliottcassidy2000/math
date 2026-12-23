# 220 — Sharp *total* sparse quantum copy-penalty constants on cubic K3,3, Möbius 8, and Petersen

Source [quantum entropy beyond strong subadditivity](https://github.com/anthropics/crypto-notes/tree/main/notes/000220-quantum-entropy-new-inequality), tree 6f47d57bdcb17d90399eb002b1cba2d797429632. The paper proves Zhang–Yeung plus a copy penalty Delta_complete on 28 systems by typical-subspace equality tests, mirrored gluing and approximate second sample; the Vámos cloned hypothetical entropy vector still violates it under the basic inequalities. We do not reproduce that difficult gluing or claim new four-party results.

The peer's [sparse comparison penalty](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/quantum-copy-penalty-sparse-three-connected-comparison.md) already supplies a stronger coefficient for the final copy inequality using its maximum-individual-conditional version, and proves path bounds from spare neighbors. This session instead solves the sharp previously distinct TOTAL penalty domination problem for three cubic networks (including replacing the cube by the eight-vertex Möbius ladder). The smaller support doesn't imply a smaller final coefficient than the peer's max method. Archive roots: [quantum-copy-penalty-sparse-three-connected-comparison.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/quantum-copy-penalty-sparse-three-connected-comparison.md); [complementary-exchange-dag-unit-defect.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/complementary-exchange-dag-unit-defect.md); [antipodal-clock-untrusted-shallow-ledger.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antipodal-clock-untrusted-shallow-ledger.md). In addition our earlier [Moore common-coupling rigidity](https://github.com/eliottcassidy2000/math/commit/c421de47a945420da72c67d415b6edf5c2ef2674) prices a classical nonconstant coloring by cuts; here signed quantum conditional terms rather than nonnegative disagreements require a third spare.

## Exact theorem

For a graph G on N labelled quantum systems define D_G=sum_{u∼v, ordered} S(u|v), and D*=sum_{u≠v} S(u|v). The sharp constant C in the inequality D*<=C D_G over all finite-dimensional quantum states is
 K3,3: C=3;
 Möbius ladder on 8 vertices (C8 plus antipodal matching): C=5;
 Petersen: C=7.
Furthermore these constants are the best achievable by ANY cubic comparison graph on the respective sizes, since the same Bell-pair witness bounds every cubic graph below by N-3. This claim is about total penalty, not maximum individual unread conditional. It gives explicit optimal sparse-total comparison graphs.

Proof upper. For distinct u,b,v,z, SSA in chain form and weak monotonicity give
 S(u|v) = S(ub|v)-S(b|uv)
          <= S(u|b)+S(b|v)+S(b|z).
For every ordered nonedge choose its common neighbor b uniformly and then choose helper z uniformly among b's neighbors other than u,v. All three terms are measured directed edges. For measured ordered edges just keep their term. Summing gives an inequality with coefficient for each named measured conditional. Coefficients must be kept explicitly, since signed conditionals need not be nonnegative.

On K3,3 and Petersen automorphisms act transitively on directed edges; the prescription is equivariant. If d=3, diameter=2 and N vertices, the sum of coefficients is 3N+3N(N-4), so each directed edge coefficient is N-3 (there are 3N of them). One can avoid using transitivity by the direct local count: on Petersen every nonedge has unique middle (girth5, diameter2), so for each ordered edge the first, second and helper positions each get two nonedge occurrences; direct occurrence one, total7. On K3,3 each nonedge has three middles; weighted first/second/helper positions each contribute 2/3, plus direct one, total3.

On the 8-vertex Möbius ladder, index cyclically mod8. At a middle b there are two ordinary cycle neighbors and one antipodal chord neighbor. The pair of cycle neighbors are at distance2 with a unique common neighbor b; an ordinary/chord neighbor pair has exactly two common neighbors. Therefore the first and second position sums on a directed ordinary edge each 1+1/2=3/2; on a chord each 1/2+1/2=1. Its helper position gets 1 (ordinary) or 2 (chord), because the helper is the third neighbor. In both cases add direct term, total 5. Thus D*<=5 D_M8. Exact integer/rational edge coefficient replay below.

Sharpness. Put a maximally entangled Bell pair of entropy h on any measured edge and let all other systems be independent pure systems. Its two internal directed conditionals are -h each; every directed edge from an entangled endpoint to another system is +h, and every reverse pure-system conditional is zero. Thus on any cubic graph D_G=-2h+4h=2h and D*=2(N-3)h. All three upper constants are attained by an actual quantum state, not merely a hypothetical entropy polymatroid. On a degree-two cycle with >=4 vertices the very same witness gives D_G=0,D*>0, so even finite-factor total domination is impossible. The degree-two to degree-three transition is literal; extra third spare pays the weak-monotonicity debt.

## Sharp-degree-three consequence for the copy families

Use K3,3 for each 6-system family and the Möbius ladder M8 for each 8-system family. Then Delta_complete <= 3(D_Ga+D_Gb)+5(D_Gc+D_Gd). The source theorem therefore implies ZY+100000[3(D_Ga+D_Gb)+5(D_Gc+D_Gd)]>=0 with 84 directed conditional terms in the bracket, versus 172 in Delta_complete. The repeated-label Vámos hypothetical entropy extension still has all measured same-label conditionals zero, retaining separation from the two basic inequality families. This is NOT stronger in coefficient than the peer's already published max-individual refinement; our sharp result is exact *total* domination, whose optimum is independently witnessed by Bell pairs. M8 rather than the hypercube Q3 attains the optimal cubic comparison graph constant at 8 systems by using diameter two, while the source's original copy proof is untouched.

For every k>=3 hypothetical degree-D Moore graph, nonadjacent vertices have unique middle, so analogous full-sum coefficient is 1+3(D-1)=3D-2, each helper averaged among D-2 other neighbors. Bell witness gives lower bound (N-3)/(D-2)=(D²-2)/(D-2). They coincide for D=3 (Petersen); for D=7,57 the remaining gap is real (upper 19,169; lower 47/5,3247/55), not existence evidence.

Directed coefficient replay:
```json
{
 "K33": {
  "3": 18
 },
 "M8": {
  "5": 24
 },
 "Petersen": {
  "7": 30
 }
}
```
Next 221.