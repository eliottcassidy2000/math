# Signed marks remove the reserved vertex even under the physical converse symmetry

Combining [the signed height compiler](https://github.com/eliottcassidy2000/math/blob/8e879402817bc72987ad608af580a9c34adc28fc/research/one_seam_sharp_signed_height_and_frobenius_gluing_gate_20261214.md) with [the physical converse action](https://github.com/eliottcassidy2000/math/blob/4613a684c2342c2effa5a2056928b0989bd567e5/research/frobenius_bank_swap_physical_self_converse_tournament_20261214.md) gives a cheaper actual tournament. At every even precision K≥2, in every even residue degree, use **K+2 vertices and exactly 1+2^K ordinary paths**, retaining the converse symmetry and all earlier labels. The local correction uses three signed nonzero Teichmüller marks per two-digit stage.

## One paired bank and one fixed bank

Remove the central selector vertex. The one-reversed-end-arc tournament with 2k internal vertices remains self-converse. Reflection followed by reversal of the ordered path still acts on the subset by reflected complement. Add precision vertices in symmetric pairs. On the new bits its action is (a,b)→(1−b,1−a). Keep 01 for embeddings of old marked paths. The three new banks are 00,11 (swapped) and 10 (fixed), each containing 4^(k−1) paths. The sorted path is fixed. At stage one assign mark 1 to the sorted path and the old 01 branch; their sum 2 is just a base and does not impose a previous parity restriction. Every later stage retains both the sorted mark and all old marks along the fixed embedding.

A correction a mod 4 needs three signed Teichmüller marks in these slots. For a representative of a Frobenius orbit of size d, use entries fixed by the d-th power of the combined mark and bank actions. It is enough to solve the following two local problems in K₀=F_(2^d). We use the Witt identity `[x]+[y]=[x+y]+2[sqrt(xy)] mod 4`. Signs are ± in the integral ring and not scalar labels modulo 2.

## Even d: three individually fixed signed marks suffice

Work in W₂(K₀). If the first digit c of a is nonzero, choose the first mark as +[c] or −[c], and the remaining two equal to a nonzero [x]. For either sign the missing correction runs through all ideal-2 elements except one; the two exceptional targets differ by 2[c], so their union covers the whole coset.

If the first digit is 0, write a=2[b]. For b≠0 take distinct nonzero x,y with sqrt(xy)=b, for example y=λx, x=b/sqrt(λ), λ≠0,1. Then `[x]+[y]−[x+y]=2[b]`. For b=0 take y/x a primitive cube root in K₀ (it exists because d is even). Then sqrt(xy)=x+y, and `[x]+[y]+[x+y]=0 mod 4`. Thus all three marks can be kept nonzero.

## Odd d: a conjugate pair and one signed fixed mark suffice

Since the total residue degree is even, use the unramified quadratic extension of K₀. The swapped pair is `([x],[x^σ])`, with σ the relative Frobenius; the fixed bank is a signed mark in W₂(K₀).

For a nonzero first digit c, use fixed ±[c] and choose x nonzero in K₀ itself. The pair trace is 2[x]. As above, the two signs cover the whole coset.

If a=2[b], choose any c≠0 for the fixed mark. Require x to have relative trace c, and its relative norm n to be (b+c)² with the + sign or b² with the − sign. The Witt identity verifies exactly the desired sum. Such a trace/norm pair with c≠0 is possible whenever T²+cT+n is irreducible over K₀, i.e. the absolute binary trace of n/c² is 1. The two proposed n/c² differ by 1, whose absolute trace is 1 because d is odd. Exactly one sign works by this criterion. In that case x is outside K₀ and nonzero. This handles d=1 as well as every larger odd divisor.

Thus the tuples give a decoder equivariant for the actual path action. Extending each target orbit is consistent because the chosen tuple is invariant under the d-th combined action. With a prescribed unit u for the principal Frobenius defect, add 4^(k−1) times the three-mark correction at stage k; the marked sum agrees with u mod 4^k and the earlier labels are unchanged. Absolute complex values are bounded by the ordinary path count (all signs and Teichmüller roots have absolute value one). This does not lift a Frobenius endomorphism of a branch-preserving sign ring, and it assumes no global geometry over Spec Z.

The sign is genuinely necessary in this three-bank update architecture with unrestricted nonzero unsigned labels: over the fixed F₂ orbit the fixed bank would always be 1, and the two conjugate nonzero Teichmüller marks in F₄ have trace 2 or −1. The sum only reaches 3 or 0 mod 4, not all four corrections. Signed labels close that gap without another vertex.
