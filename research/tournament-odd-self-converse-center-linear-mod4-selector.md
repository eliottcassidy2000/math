# The fixed-center mod-four selector is linear in the antipodal arc bank

2026-12-26. An all-order exact refinement of the self-converse reflection register. Let T have odd order 2m+1, m>=1, with a specified anti-involution a. This result concerns the ordinary Hamilton path count H, not just the reflected count H_a.

**Theorem.** Fix the center-to-pair arcs and every arc joining different exchanged pairs. As the m antipodal arcs vary independently, H modulo 4 takes each of 1,3 exactly 2^(m-1) times. More precisely the selector is a nonzero linear functional of their m orientation bits over F_2. Simultaneously reversing all antipodal arcs always switches H modulo 4. This holds regardless of the remaining arcs. For every odd order >=7 the half split can also be realized with all 2^m boards strong.

## Fixed center and the smaller tournament

An anti-involution cannot fix two vertices, because it would have to reverse their arc while fixing both endpoints. The odd board thus has one center c. In each exchanged pair write v_i for the member beaten by c and w_i=a(v_i), so w_i beats c. Define bits
```
p_i = 1[v_i -> w_i],
s_ij = 1[v_i -> v_j],
t_ij = 1[v_i -> w_j] = 1[v_j -> w_i]  (i != j).
```
The cross-pair block (rows v_i,w_i; columns v_j,w_j) over F_2 is
```
M_ij = [[s_ij,t_ij],[1+t_ij,1+s_ij]].
```
In particular M_ij (1,1)^T = lambda_ij (1,1)^T, lambda_ij=s_ij+t_ij. Since t_ji=t_ij and s_ji=1+s_ij, lambda is the adjacency matrix of a genuine m-vertex tournament L on the pair labels. For each j let c_j be the parity of the number of **all nonempty simple directed paths of L ending at j**, allowing the one-vertex path. Then
```
H(T) = 1 + 2 sum_j c_j p_j   (mod 4).
```
The coefficient vector has odd Hamming weight, since sum_j c_j is the parity of all nonempty directed paths in L. Partition such paths by their nonempty vertex subset: the number of Hamilton paths per subset is odd by Rédei, giving parity 2^m-1=1.

## Proof of the exact selector

The odd-cycle packing theorem (H = sum over disjoint directed odd cycle packings of 2 raised to the number of cycles) reduces modulo 4 to H = 1+2 times the number of directed odd cycles modulo 4. Reflect a cycle by applying a and reversing its orientation. Nonfixed cycles occur in pairs. Any fixed directed odd cycle has an odd polygon reflection, hence contains exactly one fixed vertex, the center c. Traverse it from c. Its first half is a path x_1,...,x_k through a partial transversal of distinct pair labels, starting at v_i (because c beats x_1), ending at x_k which beats a(x_k). Its completion by the reflected reversed half is unique. Conversely each such gated half path gives exactly one fixed odd cycle; we have not divided by a cycle length or counted rotations multiple times.

For any ordered list i_1,...,i_k of distinct pair labels, the count modulo 2 of these half paths is the matrix product of the row (1,0), followed by the corresponding M blocks and final column (p_(i_k),1+p_(i_k))^T. It is affine linear in the last antipodal bit only. The coefficient of p_j for a list ending at j is the product of the lambda entries, by the invariant column (1,1)^T. Summing lists gives c_j.

The constant term vanishes: set all p_i=0. Then every gated half path starts at some v_i and ends at some w_j. Reflect and reverse the half path, sending it to a path starting at v_j and ending at w_i. The transformation respects all arcs and the partial-transversal restriction, and has no fixed point: when length>1 its first and last pair labels would have to coincide; a one-vertex path cannot meet both gates. This is a free involution of the counted paths, so the constant is zero. Combining with the packing congruence proves the formula.

In particular each p_j with c_j=1 is a literal one-arc switch of ordinary H modulo 4 while keeping all cross-pair data and the center fixed. All antipodal arcs switched together change the selector by sum_j c_j=1. The full bank thus has an exact balanced ordinary H residue, stronger than proving merely that each residue occurs on some board. (The even board lacks a center and all odd cycles are paired, recovering H=1 mod 4.)

## Strong family and limits

For m>=3 choose the s tournament strongly connected and at least one t_ij=1. The v half and the w half are each strongly connected (converse copies). Some v_i beats w_j by the t gate; the center beats every v_i and is beaten by every w_i. Consequently every choice of the p bank is strongly connected, and each residue occurs equally often even in this entire strong family at that fixed order. Moreover the reflected Hamilton count H_a is exactly constant throughout the bank: a reflected Hamilton path on the odd board uses one member of each pair in its first half, then the center gate, followed by the reflected reversal. Neither half nor the center gate ever uses an antipodal arc. Thus for EVERY odd self-converse chart, every fixed H_a yields an exact balanced ordinary mod-four residue over all antipodal orientations, including the strong full-bank examples. The coefficient vector finds a single arc that changes residue rather than merely a seed-specific switch.

A reduced-DP check comparing against the full ordinary Hamilton count modulo 4 covers every normalized board for m=1,2,3 and 2,048 additional deterministic m=4 samples, 2,578 total. The formula itself is all-order. The coefficient vector is computable by subset endpoint DP on L, without summing over 2^m transversal choices. A polynomial-time characterization of the individual c_j is not established.

## Archive provenance and distinction

- [Odd-cycle packing theorem THM-4940](https://github.com/eliottcassidy2000/math/blob/aaf3069d0395dcb4ecfa79110681db705ff2b68a/01-canon/theorems/THM-4940-odd-cycle-packing-counts-in-every-base.md) and [folded fixed-point-free packing ledger](https://github.com/eliottcassidy2000/math/blob/aaf3069d0395dcb4ecfa79110681db705ff2b68a/research/chan-pak-folded-odd-cycle-xor-packing-and-mod-sixteen.md): the center adds invariant odd cycles absent in the even fold.
- [Reflected Hamilton gate](https://github.com/eliottcassidy2000/each-problem/commit/9076fc778c67a3320f1e4110fbdf04cf3bf7661d) and [mod-16 center witnesses](https://github.com/eliottcassidy2000/each-problem/commit/7300361d98bc08af47d9544388239832f3d42182): retain a named anti-involution and center position; the present theorem isolates a whole independent bit bank affecting ordinary H.
- [One-apex classification](https://github.com/eliottcassidy2000/math/blob/aaf3069d0395dcb4ecfa79110681db705ff2b68a/05-knowledge/results/chanpak_self_converse_core_20261118/encoder/ONE_APEX.md) and [Rule 30 signed pair transfer](https://github.com/eliottcassidy2000/math/blob/aaf3069d0395dcb4ecfa79110681db705ff2b68a/05-knowledge/results/kaczynski_rule30_signed_pair_transfer_exact_mixed_period_drops_20261212.md): use the two representative channels before folding; their shared invariant column is the exact mod-4 mechanism.

This result neither controls the higher bits of H for arbitrary cross-pair charts nor supplies an absolute H selector or a Chan–Pak proof.
