# A blind seam reset has an exact quotient, not just a lost-digit count

Consider the odd-prime canonical reverse-read bank of a paired-height diagram D=(T_i,e_i), and append a completely blind rail (B,B). Write K_B for the new bank, identified with its projection onto the original rails (the extra read is zero). Write D_{≤B} for the capped diagram with T'_i=min(T_i,B), e'_i=min(e_i,T'_i). There is a natural exact sequence of additive groups
```
0 → K_B → bank(D) → bank(D_{≤B}) → 0,
```
with the last arrow reducing each q_i modulo p^T'_i. In particular it identifies the group type of the information erased, not only its size. Its Smith factors can be computed by the existing Pareto tree, now on the capped diagram.

**Proof.** The pairwise criterion remains valid on truncation: each new overlap is the old overlap capped at B, with the same exponents truncated to that overlap. The extra blind rail enforces exactly q_i=0 mod p^min(T_i,B), so the kernel is K_B.

For surjectivity there is nothing to prove when B≤E=max_i e_i: the capped diagram has a blind rail of maximum height, hence zero bank (pair each other rail with that one). Suppose B>E and use w_i=p^e_i q_i. Defects are unchanged. Short rails with T_i≤B already have their full precision. For the tall rails with T_i>B, all capped pair weights equal B+min(e_i,e_j), their entire common capped precision. Choose any integer representative of the capped w_j for a tall rail with greatest defect and lift every tall w_i by reducing that common integer at its own original precision. This preserves all tall–tall congruences automatically and all short–tall congruences because their weights are unchanged and lie within both capped precisions. It also preserves every zero pin: B+e_i≥2e_i. If no tall rail exists there was no truncation. Thus every capped read lifts.

The same statement holds for the principal automorphism receipt groups by p-adic log(1+w_i), or directly by multiplying principal units on the split coordinates; one adds a pin of depth one. No canonical section is implied. Even a single positively defective live rail gives a generally nonsplit extension C_(p^(T−e))→C_(p^(B−e)) when e<B<T.

**A reset filtration.** If E<B≤T*=max_i T_i, truncation erases precisely B−E base-p digits in cardinality, because the capped diagram's maximum height is B and its maximum defect remains E. Before depth E the quotients are zero; after T* the whole bank is erased. For successive integer depths B in (E,T*], the nested kernels have index p at every nontrivial step. The exact sequence determines the calendar of lost digits independent of the number of registers, but the quotient can have more than one Smith factor. The ability to lift does not provide a reversible reset or an ordinary Aut transition.

Example: (T,e)=(4,2),(6,0) has bank C_(p²)². At B=4 its erased quotient is C_(p²) and the retained bank is C_(p²). At B=5 the erased quotient is C_(p²)×C_p and only C_p remains. Compare the Pareto cost 2S−M: the reset probes consume the spare height one digit at a time, while the actual bank need not decompose compatibly with those probes.
