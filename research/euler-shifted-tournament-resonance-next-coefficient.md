# The second characteristic coefficient counts marked cycle replacements

The [first characteristic resonance](https://github.com/eliottcassidy2000/math/blob/cd08e5fe06d7ca81432676feed3f7d2c580870cf/research/shifted-tournament-residue-characteristic-cycle-resonance.md) of the shifted tournament label test counts directed $p$-cycles in odd characteristic $p$. The next coefficient detects something different: when one external vertex can substitute for a cycle vertex while preserving both named adjacent arcs.

Let $C_p$ count directed $p$-cycles, once per arc set. Let $D_p$ count triples $(C,i,v)$ where $i$ is a vertex of a directed $p$-cycle $C$, $v\notin C$, and the arcs from $i$'s predecessor to $v$ and from $v$ to $i$'s successor both exist. In the difference between the characteristic-$p$ and stable success polynomials, the coefficient of $q^{-p}$ is exactly
$$
C_p\left[p(n-p)+\binom{n-p}{2}\right]-D_p/2.
$$
Thus the first two coefficients together recover the replacement count $D_p$, not just the cycle inventory. The division by two is over the integers, including when the labels live in characteristic three.

**Proof.** A newly consistent arc set of graphic rank $p$ contains an undirected simple cycle with nonzero signed winding divisible by $p$. Its component has at most $p+1$ vertices. The simple cycle cannot have length $p+1$, because winding has the same parity as cycle length and $p$ is odd; also $2p>p+1$. It therefore has length $p$ and is directed. On its vertices all residues in the forced affine $\mathbb F_p$ line occur once. There can be no extra core chord, because labels along a legal edge differ by the fixed forward increment.

There is only one extra unit of graphic rank. It may be a disjoint edge, contributing $\binom{n-p}{2}$ choices per core, or a single new vertex attached to the core. A one-edge attachment gives $p(n-p)$ choices per core, regardless of its orientation; these two cases have sign $(-1)^{p+1}=+1$. With more than one attachment, the label of the new vertex must equal the label of a unique core vertex $i$. Exactly two distinct core vertices can be its neighbors, namely $i$'s predecessor and successor, with the orientations specified in $D_p$. The attachment set then contains exactly two directed $p$-cycles: the original and the one replacing $i$ by $v$. Indeed any cycle through $v$ must use its unique incoming and outgoing arcs, and then follow the original directed cycle back. Each such set is counted twice by $D_p$ and has sign $(-1)^{p+2}=-1$. These cases exhaust rank $p$.

For instance on four vertices in characteristic three the source- or sink-adjoined directed triangle has $(C_3,D_3)=(1,0)$, giving next coefficient 3. The strong type has $(2,2)$, giving 5. This is a finite counting result, not a claim about prime distribution or global arithmetic descent.
