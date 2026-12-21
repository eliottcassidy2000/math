# Exact halting heights inside the fixed free group F₂

**Claim.** There is a uniform compiler from a Turing machine M to a subgroup H(M) of the fixed free group F(a,b), specified by a total membership algorithm, for which the relative normalizer tower first stabilizes exactly after h steps if M first halts at step h (including h=0). If M never halts all finite inclusions are strict and the first stabilization is at ω. This is not ordinary Aut of a finite group.

## 1. A distributed Ferrers clock

For i≥1 let R_i=F₃[t]/tⁱ and A_i be the cyclic group of order the least *positive* power 3^e≥i (e≥1), with generator acting on (R_i,+) by 1+t. This is an action by the characteristic-three binomial identity. Put G_i=R_i⋊A_i and G=⊕G_i. All elements have finite odd order; the group and a surjective enumeration of its elements are computable.

For each i, simulate the initial machine through step i−1. Set a_i=i if no halt has occurred by then, and a_i=0 otherwise. Define J_r=⊕_i ((t^{max(a_i−r,0)})⋊A_i). The zero ideal is (tⁱ), not (t⁰). Membership is decidable from finite support. If (x,c)∈G_i, conjugation of the clock generator changes its translation by −tx. Since the ideals are invariant under the entire clock, (x,c) normalizes (t^k)⋊A_i iff tx is in (t^k), iff x is in (t^{max(k−1,0)}). Thus N_G(J_r)=J_{r+1}: every active Ferrers column drops one unit, independently. The free group construction below leaves that operation untouched.

## 2. A single marked parity bit keeps the clock in its lane

Use the fixed group F=F(a,b). The kernel B of exponent sum in a has free basis b_j=a^j b a^{-j}, j∈Z. This is Schreier rewriting, also found by walking a signed a-height while scanning a word.

Define a surjection q:B→G×C₂ as follows. Send b₀ to (1,1), send b_j for j>0 to (g_j,0) using a computable enumeration covering G, and send b_j for j<0 to (1,0). Put H_r=q⁻¹(J_r×{0}). This is a uniform membership algorithm on words of F: reject nonzero a-height, rewrite in the b_j basis, then use finite supports and bounded simulations. The distinguished parity is exponent sum of b₀ modulo 2.

Inside B the normalizer of a full preimage is the full preimage of its normalizer, so N_B(H_r)=H_{r+1}. To exclude all of F∖B, write f=z a^k with z∈B and k≠0. The image of b_{−k} in G has odd order d; then b_{−k}^d∈H_r at *every* rung. But f b_{−k}^d f⁻¹=z b₀^d z⁻¹ has parity one, which conjugation by z cannot change. Thus f fails the normalizer test. The same argument applies at ω.

If M halts at h, the active a_i are exactly i=1,…,h; at r<h the factor i=h changes, and at h the clock equals G. If M never halts, the active heights are 1,2,… and at finite r column r+1 still changes. The union of the J_r is G because elements have finite support. Hence H_ω=q⁻¹(G×{0}) in the nonhalting case, self-normalizing by the same parity witness. The complete common relative terminal group is this subgroup, not the ambient free group.

## 3. Scope, recurrence, and replay

The prior direct-sum Recamán normalizer clock supplied the finite-support idea; the Frobenius-slot construction supplied the one-digit inverse-image rule. The new step is a *single protected source bit* that forces every ambient normalizer into the correct subgroup of a two-generator, finitely presented ambient. It is the counterpart of retaining sign or phase at a moving seam. There is no repeated machine simulation by the normalizer operator: simulation is used only, for a bounded number of steps, in the initial membership program. A strict finite rise has a named witness in column r+1 on the nonhalting branch; detecting the absence of witnesses at **all** columns is the undecidable part.

Direct enumeration at i=1,…,5 checked all 20 local ideal cutoffs, testing the conjugation translation against every clock exponent. For i=5 the normalizer orders in order k=0,…,5 were 2187, 2187, 729, 243, 81, 27. The argument above, not the enumeration, supplies all i.

For a compatible finite tournament read, take any finite product of the G_i and a left-invariant Cayley tournament (split nonidentity inverse pairs, possible because the order is odd). Left translation by g carries the right-coset partition of J to that of gJg⁻¹, and preserves the partition iff g normalizes J. This models the named translation subgroup only; it does not assert that the full automorphism group of the tournament is the translation group.

The finite centerless ordinary-Aut version cannot encode halting by finite stabilization, by [Wielandt’s theorem as summarized by Hamkins](https://jdh.hamkins.org/howtall/). For a finite seed with center, instead of normalizer iteration, no reduction is claimed here.
