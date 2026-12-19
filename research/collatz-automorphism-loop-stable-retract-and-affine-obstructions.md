# What a Collatz-to-automorphism cycle encoding has to preserve

A finite abstract loop means a sequence G_i with G_(i+1)=Aut(G_i) and G_r≅G_0; the chosen return isomorphism is not the canonical composite of conjugation maps. A canonical isomorphism at a step means completion and has no further strict stages. A centerless group embeds at every subsequent step: the centralizer of its inner automorphisms in Aut(G) is trivial, since α Inn(g) α^−1=Inn(α(g)). Thus any nontrivial finite abstract cycle must have nontrivial center at **every** phase, or the orders are nondecreasing around the loop and must all be equal, forcing completion. A centerful abstract fixed point is not new: the order-eight dihedral group already has this property, and its canonical limit at ω is C₂, as in [Hamkins's paper](https://arxiv.org/pdf/math/9808014).

## A common retract for every repeating phase

Let K_i be the set of elements of G_i killed by some later canonical conjugation composite. It is a characteristic subgroup (the canonical maps are natural for group isomorphisms), and K_i is contained in the upper hypercenter Z_∞(G_i). Indeed, each successive kernel layer pulls back a center of the next group; the length-j kernel is inside Z_j(G_i). The ascending kernels stabilize in each finite group.

Fix a phase G_i and identify the group after one turn with G_i by any abstract isomorphism. The resulting endomorphism f has iterated kernels exactly the canonical kernels after whole turns, by naturality. For sufficiently large t, ker f^t=K_i and f restricts to an automorphism on J=im f^t. Choosing a still larger exponent divisible by the order of f|J makes f^t a retraction onto J. Hence
```
G_i ≅ K_i ⋊ J,   J ≅ G_i/K_i ≅ G_ω.
```
All phases have the same quotient J up to isomorphism: the induced canonical maps after dividing by K_i are injective, and all have equal orders around the cycle. This also identifies the group at the direct limit. The complement need not be canonical, but the killed subgroup and quotient are. J has order dividing the gcd of the phase orders. Moreover every phase has the same hypercentral quotient J/Z_∞(J), since taking the upper hypercenter commutes with quotienting by a subgroup of the upper hypercenter. In particular a cyclic or nilpotent stable quotient means **all phases are nilpotent**, not just the last one.

**A prime obstruction.** For every prime p dividing |K_i|, let P be its Sylow subgroup in the finite nilpotent group K_i. P is characteristic in K_i, hence normal in G_i. Since P is hypercentral, [P,G_i] is proper in P: repeatedly commuting P with G_i would otherwise never become trivial. In the split product,
```
G_i^ab ≅ (K_i/[K_i,G_i]) × J^ab.
```
The quotient K_i/[K_i,G_i] has exactly the prime divisors of K_i, by the separate Sylow decomposition. As Z(G_i)⊂K_i, every prime dividing the center of a periodic phase divides its abelianization. No nontrivial finite abstract cycle can therefore contain a perfect phase, or any phase whose center order and abelianization order are coprime. For the Hamkins D₈ fixed point this gives K of order four, stable factor C₂; it does not say centerful fixed points are complete.

## What the marked odd tables cannot do

Write T for the shortcut Collatz map, T(n)=n/2 on even n and (3n+1)/2 on odd n. Suppose a proposed bridge assigns a finite group H_n of order A n+B and asks Aut(H_n)≅H_(T(n)), for all n, with A>0, gcd(A,B)=1 and A+B odd. On n≡3 mod 4, the orders run in the primitive progression 4A k+3A+B. By Dirichlet there are arbitrarily large prime orders there. At a prime-order input H_n must be cyclic and |Aut(H_n)|=|H_n|−1, while |H_(T(n))|>|H_n|. Contradiction. The same proof works for the odd-only accelerated map on this progression (there is exactly one halving). In particular the 4n±1 marked-table modulus cannot literally be a group order in such a simulation; it may still label structure rather than size.

This does not rule out structural encodings or reductions. A Collatz reduction must account for both divergent positive paths and nontrivial cycles, or explicitly restrict itself to the cycle question. A finite-path analogy alone does not supply either direction. The supplied [Hajiaghayi–Yun paper](https://arxiv.org/abs/2612.22610) is on Group/Directed Steiner Tree; no complexity assertion from it is used here. Its grouped-terminal perspective is useful as a reminder to transport the actual common quotient rather than just repeat an integer label.

Archive parallels: [the marked height-ω examples](https://github.com/eliottcassidy2000/math/blob/704336e8a519dfc8d8e66ffbe5c5963a5189f19f/research/littlewood-marked-binary-automorphism-tower-exact-height-omega.md) distinguish reaching a limit from an abstract finite loop; [the Rule 30 marked vacuum](https://github.com/eliottcassidy2000/math/blob/55fa3d53fe4288ac7f9bdcbf58ca94f5ef6984bc/research/rule30-alternation-two-site-all-gap-readback.md) shows how one omitted initial constraint can distinguish real and synthetic cycles; [the pendant phase-reset cycle test](https://github.com/eliottcassidy2000/math/blob/a4a23376101da66a73a07fb4c2b5e2ef7dc08bd7/research/hardy-phase-reset-all-short-corrections-cycle-span.md) is a separate model where edge realization, not a size match, certifies closure.
