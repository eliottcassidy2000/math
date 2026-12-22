# The Hamiltonian terminal-count decoder reads the entire block placement
2026-12-22. Extend [Q's arbitrary inner-triangle book construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797965480402159), which has F=2^s6^r two-palettes and H=3^r+2^s12^r Hamiltonian paths for A→b→c→A with A an ordered sum of s singleton blocks and r directed triangles. Those two scalars deliberately forget the placement. A more informative but still unordered Hamiltonian observer recovers it exactly.

**Theorem.** The multiset of Hamiltonian path terminal counts e_v alone reconstructs the actual ordered block word for this entire family (and hence determines its isomorphism class). Put d_i=1 for a singleton block and d_i=2 for a directed triangle block, and t_i=sum_(j<i)d_j. Then
```
e_b=e_c=3^r,
e_v=3^r·2^{t_i}   for each v in block i,
s_v=3^r·2^{Σ_(j>i)d_j}   for each v in block i,
s_b=s_c=3^r.
```
Here s_v counts paths starting at v. The multiset of terminal counts distinguishes all binom(s+r,r) placements, not just those up to reversal.

## Derive the literal terminal factors
For any tournament B, write H(B) for its Hamiltonian path count, H(empty)=1, and Q(B)=Σ_{U⊆B} H(U)H(B\U). Let A=A_1→...→A_l be an ordered sum. Any Hamiltonian path in the book either starts at c, passes through A and ends at b, or uses b→c consecutively with a split U before b and A\U after c. Thus the paths ending at b count H(A), and those ending at c correspond to U=A in the split formula, also H(A).

Fix v in component A_i. To end at v, a path must take the split case. All later components A_j (j>i) have to be entirely before b, for otherwise a later component would force a later terminal. Earlier components may independently split across b,c. The current component splits U_i⊆A_i\{v}, with its second part ending at v. Therefore
  e_v = [prod_{j<i} Q(A_j)] [prod_{j>i} H(A_j)] E_i(v),
where
  E_i(v)=Σ_{U_i⊆A_i\{v}} H(U_i) e_v(A_i\U_i).
A singleton has H=Q/2=E=1. A directed triangle has H=3,Q=12,E(v)=3 at each vertex: U_i empty contributes one path ending at v; exactly one of the two one-site choices contributes an oriented two-site path ending at v; the two-site choice contributes one. Thus E_i(v)=H(A_i) in both cases, and Q/H=2 or4. The displayed terminal formula follows, and the initial formula follows dually by reversing the order and all orientations.

## Decode the word from an unordered endpoint multiset
The minimum observed terminal count is 3^r. Divide every count by this minimum. Remove two copies of the value 1 (the singleton outer anchors); the remaining multiplicities at powers 2^{t_i} are 1 for a singleton block and 3 for a cyclic block. The exponents t_i strictly increase and their successive increments are 1 or2 respectively. Reading the distinct remaining exponents in order therefore reconstructs every letter of the block word. The two anchors need not have been named in the observed multiset: their two equal minimal counts can be removed without knowing their identity. For r=0 the same argument reads an all-singleton word.

As a consistency check, the contribution of block i, divided by 3^r, is |A_i|2^{t_i}=(2^{d_i}−1)2^{t_i}=2^{t_{i+1}}−2^{t_i}. Hence the sum across all internal vertices telescopes:
  H=3^r[2+Σ_i(2^{t_{i+1}}−2^{t_i})]=3^r(1+2^{s+2r}).
The endpoint distribution is consequently a dyadic interval encoding, with singleton and triangle steps doubling and quadrupling the clock. An equivalent two-sided probe is
  s_v e_v / 3^{2r}=2^{s+2r−d_i}
for each internal vertex v, distinguishing the two block types by one bit of product height. Both anchors have product ratio 1; at tiny sizes this can collide with internal products, so the terminal multiset decoder is the general statement.

The bivariate pair (F,H) loses the entire placement but the unordered terminal spectrum restores it. In particular the third-place n≥8 book classes have identical F,H yet their Hamiltonian terminal distributions distinguish all n−4 possible positions. This is an actual finite version of the source paper's covering-versus-decoding distinction: the target class can lie in a named count fiber without its address being recoverable until an appropriate structured read is added. It also provides a concrete marked-path dictionary beyond just Chan–Pak scalar counts, without implying a proof of the conjecture.
