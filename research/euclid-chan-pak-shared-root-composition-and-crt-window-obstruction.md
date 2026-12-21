# Exact shared-root composition and the Chan–Pak CRT width obstruction

Use [Hadamard's bilateral carry](https://github.com/eliottcassidy2000/math/blob/76dbda768c2dce81062146f1e911d59836532f19/research/hadamard-chan-pak-bilateral-tower-persistent-count-windows.md) and the [rooted-size atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/rooted-size-change). Identify roots of A and B, keeping all root contacts and directing A-root entirely toward B-root. With I incoming-relaxed, O outgoing-relaxed, W both, E/S endpoint counts, and P deletion count, the output obeys
```
P=P_A P_B,   E=P_A E_B,   S=S_A P_B,   W=W_A W_B,
I=(I_A−P_A)W_B + P_A I_B,
O=W_A(O_B−P_B) + P_B O_A,
H=(I_A−P_A)(O_B−P_B) + P_A(H_B−S_B) + P_B(H_A−E_A) + E_A S_B.
```
Thus the full carry again closes, and H is affine in each incoming H with gains P_B and P_A rather than multiplying the two H values.

To prove the H formula, split the output path at the root. On either side of the root it uses its A portion before its B portion. Classify according to whether a B portion before and an A portion after the root are present. When both occur, only A's exit and B's entry are tested: they give I_A−P_A and O_B−P_B. With just B before, A is entirely before and its root contact is not tested, giving P_A(H_B−S_B). With just A after, conversely obtain P_B(H_A−E_A). With neither, the root directly bridges the two shores, giving E_A S_B. The endpoint formulas follow from the order. Applying the same split to incoming- or outgoing-relaxed root contacts gives I,O,W.

## Exact width obstruction

For several independently varying common-carry inputs, write P_tot=∏P_i. The exact variation set is the sum of the local variations weighted by P_tot/P_i.

- If an odd prime divides two distinct P_i, all counts agree modulo it. Thus they cannot contain any consecutive-odd pair.
- If the P_i are pairwise coprime, modulo P_i the final count sees only the local H_i, with invertible scale P_tot/P_i and fixed offset. Let r_i be the number of local H_i residues. A run of L consecutive odds needs min(L,P_i)<=r_i. Any unsaturated local set r_i<P_i caps the final width by r_i. The full modular image is nevertheless the CRT product of the local images, so it does not measure interval width.
- P_i=1 cannot supply invisible variation. The deleted shore is transitive, since any directed triangle raises the count by the odd-cycle expansion. With q vertices in increasing order, W_i=2^q and I_i=1+Σ_j 2^(q-j), summed over old vertices beaten by the root. This follows by choosing the right subset and its least vertex. Hence W_i and I_i recover its order and all root contacts, determining H_i.

## Coprime example, checked by direct subset DP

A has five nonroot vertices, lexicographic mask 76 (bit 1 directs lower to higher index), and the root beats subset mask 3 or 5. Heights 41,43 share carry (57,78,120,9,6,15). B has six nonroot vertices; use (orientation mask, beaten subset mask)=(16,12) or (83,34). Heights 65,69 share carry (89,152,224,11,6,17). The four glued twelve-vertex tournaments have **7153, 7187, 7213, 7247** paths, all with carry (10743,17526,26880,165,102,255). The two independent gains are 34 and 60 and gcd is 2, but no adjacent odds occur. Both counts and input profile data were tested by exact subset DP.

This is a finite exact-height construction and a limitation of this composition, not a proof of [Chan–Pak Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17). A widening proof needs either a different composition or local saturated families.
