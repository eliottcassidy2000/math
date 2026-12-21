# Serial product for the exact bilateral Chan–Pak carry

Take two marked tournaments A,B, identify their marked vertices v, and orient all edges from A−v to B−v. This is an associative physical operation on marked tournaments. Use (H,I,O,W,E,S,P) from the [bilateral replay](https://github.com/eliottcassidy2000/math/blob/76dbda768c2dce81062146f1e911d59836532f19/research/hadamard-chan-pak-bilateral-tower-persistent-count-windows.md). Subscript the two inputs by A and B. Then
```
H = P_B(H_A−E_A) + P_A(H_B−S_B)
  + E_A S_B + (I_A−P_A)(O_B−P_B).
```
This holds also if we relax edges incident to v, so it computes I and O by relaxing both factors first. Furthermore W=W_A W_B, E=P_A E_B, S=S_A P_B, P=P_A P_B.

Deleting v from a path leaves two possibly-empty ordered paths, the prefix and suffix. If both neighbors of v were in A, B belongs wholly to the suffix; if both were in B, A is wholly in the prefix. Include paths starting at v in the first case if their successor is in A, and paths ending at v in the second if their predecessor is in B. The terms P_B(H_A−E_A), P_A(H_B−S_B) also include respectively a split directly after an A-prefix and before a B-suffix only when the other block is not needed there, by the exclusions shown. More precisely for the first term, take any A-path not ending at v and append the B-path (all old endpoints other than v point forward). For the second term take a B-path not starting at v and prepend the A-path. When the predecessor lies in A and the successor in B, the two shores must each be whole, giving E_A S_B. In the reverse crossing, the suffix starts at v inside A, and the prefix ends at v inside B. In A add all incoming arcs to v: the relaxed path selects precisely the prefix portion of A followed by its A-suffix starting at v. The P_A choices ending at v are allowed too: they represent A wholly on the prefix with the physical suffix in B. That case is not a reverse crossing and is already in the second term. So exclude them. The mirror reasoning excludes P_B on the other shore. Choices of the two shore partitions are independent and join through forward block arcs. Finally W counts arbitrary ordered two-path partitions of the deletion; each path concatenates the two blocks, including empty portions.

Consequently if the i-th factor varies H by δ_i within a common carry, the whole result varies by exactly Σ_i δ_i ∏_{j≠i}P_j, independently. The formula preserves the six carry coordinates regardless of these choices. With k copies of a bank of r consecutive odd counts and deletion count P, this gives a single bank of k(r−1)+1 values with exact step 2P^(k−1), not 2. The coarse spacing is necessary for this operation on equal-P banks, and quantifies what must be repaired rather than assuming the windows overlap.

At order eight an exhaustive census (456 deletion representatives and all root orientations) still gives maximum consecutive-odd bank length three. It does give a bank with deletion count **151**: masks 1195070 and 727357 give (H,I,O,W,E,S,P) = (423 or 425,550,1271,1796,102,35,151). In a serial row of k≥3 equal-carry factors all with deletion count P, the same product gives
```
H ≡ I·O·W^(k−2)  (mod P).
```
Indeed I multiplies by W on its left modulo P and O multiplies by W on its right; E and S disappear from the last join. Therefore the broadening from the 151 bank never imposes the common deletion prime 151, unlike the 41/43 bank (its deletion count 15 and both I and O divisible by 3). This doesn't prove infinitely many of the new counts prime.

Independent enumeration tested the product on 5,476 pairs of labeled rooted cores of orders 2–4. The fast census computes the start/end path counts on every subset of T−v; the oriented splice matrix is C_xy=Σ_U end_x(U)start_y((T−v)−U). Four sums of that same matrix give H,I,O,W.
