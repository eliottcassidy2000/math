# Fixed perfect complete central quotient forces the reverse ray to split

[Hadamard's nonabelian reverse ray](https://github.com/eliottcassidy2000/math/blob/7c6d5ed5b74f94ca6205fdd4c1f3fca1f0b112a8/research/hadamard-aut-tower-fixed-terminal-nonabelian-reverse-ray.md) attaches an inert complete perfect group to Erdős's ternary reverse clock. Here is a rigidity test for attempts to make that clock directly indecomposable by gluing the center to the nonabelian factor.

Let S be a finite perfect complete group (in particular centerless), and suppose G/Z(G)≅S. Write Z=Z(G), Q=[G,G] and D=Z∩Q. Then
```
G=Q Z,      Q is perfect,      Q/Z(Q) ≅ S,      Z(Q)=D,
Aut(G) ≅ S × Aut(Z; D pointwise).
```
This does not require D to be trivial, does not assume Q itself is complete, and allows a genuine central product G.

Proof: the perfect quotient implies G=QZ. Since Z is central, [G,G]=[Q,Q], proving Q perfect, and anything central in Q commutes with QZ, proving Z(Q)=D. Every automorphism induces an automorphism of S, which is uniquely inner. Remove that inner automorphism using an element of G. The remaining automorphism acts trivially on S and on Q: for q∈Q, sending q to q times a central factor gives a homomorphism Q→Z, and Q is perfect. Its only freedom is its restriction to Z, which fixes D pointwise. Conversely every such restriction extends uniquely by the identity on Q, using G=QZ and agreement on D. This kernel commutes with Inn(G): an automorphism trivial on G/Z(G) fixes every inner automorphism under conjugation. This proves the direct product.

**Reverse-ray consequence.** On an infinite reverse ray all of whose central quotients are the same S, every rung is itself the successor of another rung within this class, so every rung splits as S×U. Since its central quotient is S and groups are finite, U/Z(U) is trivial; thus U is abelian. The ray reduces to the ordinary abelian reverse-ray problem on the second factors. In particular the infinite nonrepeating rays are precisely the split ternary ones (up to starting position), using the [abelian classification](https://github.com/eliottcassidy2000/math/blob/9562ae60429b384e206d4b52d76542e209c8d5a7/research/erdos-tower-halting-escape-normal-form-and-recaman-tournament-clock.md). A stationary perfect complete central quotient cannot support even a single directly indecomposable nonterminal rung of an infinite reverse ray. An indecomposable construction must change the quotient, or use a quotient that is not both perfect and complete.

**Concrete glued clock:** Suppose Q is perfect with Q/Z(Q)=S as above and Z(Q)=C_p. Glue its center to the order-p subgroup of C_(p^r), obtaining G=(Q×C_(p^r))/ΔC_p. Then Z(G)=C_(p^r), and the register group in Aut(G) is precisely the units congruent to one modulo p. For odd p it is C_(p^(r−1)); for p=2 it is the full unit group. In every case the first honest Aut step splits off S, so this gluing does not internalize a ternary reverse update.

Finally, independently of the quotient assumption, an infinite reverse ray of pairwise distinct types ending at a complete finite group must eventually be entirely centerful. A reverse step from one centerless group to another strictly decreases order (the forward inner embedding is proper). Once the reverse ray reaches a centerful rung it cannot later reach a centerless rung, since automorphism groups of centerless groups are centerless. Thus unbounded reverse paths must keep supplying centers, not just nonabelian factors.
