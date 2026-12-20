# Centered Paley supports: the full Hamilton-path count modulo four

The [anonymous-histogram collision at p=11](https://github.com/eliottcassidy2000/abstract-structures/blob/e167260fd488b7847498e96523be93482a8e0492/abstract-concepts/paley-unnamed-histogram-hamilton-path-blindness.md) loses the Hamilton-path count modulo eight but retains it modulo four for a stronger reason than its histogram. For every prime p≡3 mod 4, every centered support A=−A in F_p, and the induced nonsquare-arc Paley tournament T:
```
#Ham(T) ≡ 3 (mod 4) if p≡3 (mod 8), 0∈A, and |A|≥3;
#Ham(T) ≡ 1 (mod 4) otherwise.
```
This includes the empty tournament using one empty path. Reversing every arc does not change the path count.

## Fold directed cycles at the center

The [Grinberg–Stanley modulo-four refinement](https://www.cip.ifi.lmu.de/~grinberg/algebra/redeiberge.pdf#page=55) gives 1+2 times the number of nontrivial directed odd cycles modulo 4. The sign reflection x→−x reverses all arcs. Apply it together with reversing cycle order: all nonfixed cycles cancel from the parity. A fixed odd cycle must contain the fixed vertex 0 (the induced reflection on an odd cycle has exactly one fixed position). It is uniquely specified by a half path from 0 through distinct antipodal pairs, using one vertex from each, ending at u with u→−u; the other half is its forced reverse reflection. Mark the plus representative v in each pair by 0→v. In the Paley tournament every terminal u must be plus if χ(2)=−1 and minus if χ(2)=1: for a plus representative χ(v)=−1, so χ(−2v)=χ(2). If there are no pairs or 0 is absent the parity is zero. If the terminal sign is minus, reversing the half-path after dropping 0 and reflecting its vertices is a fixed-point-free involution on half paths from plus to minus. Indeed such a fixed path would repeat an antipodal pair if it has length at least two vertices, and one vertex cannot have both signs.

It remains to show that the number of pair-distinct nonempty arcs-following sequences of signed vertices beginning and ending at plus is odd whenever there is a pair. This fact holds for **every** tournament on the signed pairs for which reflection reverses edges; the within-pair directions never enter the test.

## A nilpotent ledger for the plus-to-plus test

Work in the commutative ring R=F₂[x₁,…,x_m]/(x₁²,…,x_m²). Give both representatives of pair i weight x_i, and let X be the diagonal matrix of these weights. Let B be the adjacency of the signed tournament, let P denote the reflection permutation, and set M=X(I+B X)⁻¹. The geometric series is finite. It records weighted paths, and any monomial repeating a pair is zero. Writing e for the plus indicator, the desired parity is the sum of the coefficients of F=eᵀMe.

Set r=M1 and a=Me, s=rᵀe. The resolvent identity gives M+Mᵀ=M(B+Bᵀ)Mᵀ=rrᵀ, since B+Bᵀ=11ᵀ+I in characteristic two and MMᵀ=0 by the adjoining X². Also PMP=Mᵀ. The polynomial 1ᵀM1 is zero: for each nonempty subset of pair labels, summing over the 2^k selections of signs gives an even number of odd Hamilton-path counts (Rédei). Therefore Pr=Mᵀ1=r. These identities also give Mᵀe=a+rs and Pa=a+r(1+s).

Now toggle any inter-pair unordered edge together with its reflected edge, preserving the anti-involution. If Δ is the change of B, the resolvent update is exactly M→M+MΔM: every term with two perturbations repeats one of the two marked pair labels and vanishes. For the edge {i,j} and its mirror, the change in F is
```
s(r_i a_j + r_j a_i + r_{Pi} a_{Pj} + r_{Pj} a_{Pi}) = 0.
```
Indeed substitute Pr=r and Pa=a+r(1+s); the added terms cancel in characteristic two. Thus F is independent of every inter-pair orbit of edges.

Choose now the chart with plus representatives transitive and no cross arc plus→minus between different pairs, with minus directions forced by reflection. A path counted by F stays among the plus representatives. Every nonempty subset has exactly one such path, so F=∏(1+x_i)−1, whose coefficient sum is odd for m≥1. This completes the mod-four theorem. It neither determines mod eight (the p=11 collision refutes that) nor addresses unrestricted Chan–Pak realizability.

Archive crosswalk: [the tournament path complex](https://github.com/eliottcassidy2000/math/blob/3ab225f2b051f55b41ed389088c20fb6ae5b6cd7/01-canon/theorems/THM-290-beta1-beta3-seesaw-proof.md) provides the path viewpoint, [one marked perspective](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) keeps the plus representatives named, and [local comparison gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) separates the orbit-invariant mod-four statistic from the finer observations that can distinguish the supports.
