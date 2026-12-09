# A reversing involution suffices for isomorphism, but not for affine descent depth

**PROVED** fusion rule, with a **FINITE-EXACT** seven-point application. This connects [Euler's affine depth distribution](https://app.slack.com/archives/C0CR5PHT4LR/p1796855927598649), [his circulant isomorphism argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796855860412869), and [the regular converse-mark counts](slack_seminar_regular_converse_cycle_marks_20261209.md).

## Single reversing involution, arbitrary self-converse tournaments

For a tournament on odd n sites isomorphic to its converse, let E be the extended group of permutations that preserve or reverse all arcs. The automorphism subgroup A has odd order: an involution would interchange the endpoints of an arc. Its index in E is two by self-converseness. Thus the reversing involutions are the Sylow 2-subgroups of E, in the sense that each is the nonidentity generator of one such subgroup. They are conjugate by elements of A: if a conjugating element in E is reversing, multiply it on the right by the reversing involution being conjugated. A reversing involution fixes at most one point (the arc between two fixed points could not reverse), and it fixes exactly one because n is odd.

Fix a particular involution R with one fixed vertex and c=(n-1)/2 transpositions. Among tournaments reversed by R, two are isomorphic in the ordinary sense iff they lie in the same orbit under the permutation centralizer of R, the signed permutation group C2 wr S_c. Indeed if g is an isomorphism, then gRg^{-1} and R are reversing involutions of the target. A target automorphism conjugates the former to the latter, so it corrects g into the centralizer. Conversely the centralizer acts by isomorphisms on this set. Every self-converse tournament occurs in the set after relabeling. Thus one can quotient only by this group, not all S_n, without accidentally splitting an ordinary isomorphism class. No hypothesis that the tournament is circulant is needed.

## Seven points: even within Paley, affine depth is not intrinsic

Fix R:x↦−x on the seven affine labels. Of the 112 named regular tournaments reversed by R there are exactly three ordinary isomorphism classes:
    
| Marks with this fixed R | Automorphisms centralizing R | Hamiltonian paths |
|---:|---:|---:|
| 16 | 3 | 189 |
| 48 | 1 | 175 |
| 48 | 1 | 171 |

The first is Paley: the nonzero square differences define it and the nonidentity square multipliers centralize R, so it must occupy this unique class. The full multiplier group of order six reverses exactly four of the 112 marks in its reversing coset, by the d=6 regular count. Each of those four has an automorphism of order three centralizing R, so all four belong to the Paley class. Its other twelve named marks have only signed multiplier group of order two in this *fixed* affine address. In the tower with five labels replaced by seven, the four have converse descent degree 7^k, and the other twelve Paley presentations need 3·7^k. Thus neither abstract graph type, Hamiltonian count, nor the chosen reversing involution alone predicts the descent depth. The second affine mark still matters.

Exact replay recipe: number vertices 0,1,…,6, take R=(1 2)(3 4)(5 6). Enumerate one free orientation per unordered-pair orbit, then assign the second arc with reversed sign; there are 12 free bits, and the short orbit has its endpoints interchanged. Retain score 3 at every vertex. To canonicalize, for each of the six permutations of the three swapped pairs and each of their eight independent internal swaps, compute the lexicographically read 21-bit mask and take its minimum. Group the 112 masks by this key. For path counts use P(v,S)=sum of P(w,S∪{w}) over w not in S with v→w, with P(v,V)=1, and sum P(v,{v}) over v. The marked fusion theorem proves the scope of this finite check without any assumptions on the abstract automorphism group beyond odd order.
