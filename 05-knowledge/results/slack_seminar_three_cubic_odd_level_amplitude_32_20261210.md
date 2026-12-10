# Three disjoint cubics: both levels need amplitude 32

Let $Q$ be the XOR of three disjoint cubic monomials. There is **no** amplitude-16 integral lift whose nonzero support in frequency is $Q=1$. Amplitude 32 is attainable by [splitting the three monomials as one and two](slack_seminar_disjoint_monomial_zero_sets_optimal_walsh_lifts_20261210.md#). The opposite level $Q=0$ also needs amplitude 32 by the dual contraction below.

Translate the unique point of each three-bit block where its cubic monomial is one to the zero label. Frequency support $Q=1$ then consists of the origin (all three cubic values one) and the three regions where exactly one block label is zero and both other labels are nonzero. Put any signs on these sites. Denote the transform of this signed frequency function, before amplitude scaling, by
\[
 T(s,t,u)=\epsilon+A(s,t)+B(s,u)+C(t,u),
\]
where $\epsilon=\pm1$ is the origin sign. The transform $A$ is that of the signed region with third frequency block zero and its first two blocks nonzero, and likewise for $B,C$. Each pair transform sums to zero over either of its active spatial block variables, by character orthogonality: there is no point with zero frequency label on an active block.

If the amplitude were 16, integrality of the inverse on $2^9$ points would require $32\mid T(s,t,u)$ everywhere. Sum over the eight values of $s$. The terms $A,B$ vanish, leaving $8(\epsilon+C(t,u))$, so $C(t,u)\equiv-\epsilon\bmod4$. The other two summations analogously give $A,B\equiv-\epsilon\bmod4$. But then $T\equiv\epsilon-3\epsilon=-2\epsilon\not\equiv0\bmod4$, a contradiction.

This uses the three-way pattern of *which blocks vanish*, not the degree or spectrum magnitude of the unsigned support. The origin is counted once in the table but paid for three times by the contracted views, and the residual parity is the obstruction.

## The even frequency level

On $Q=0$, after the same translation, either exactly one block label is nonzero (three regions of seven sites) or all three are nonzero. An arbitrary signing has transform
\[
 T(s,t,u)=A(s)+B(t)+C(u)+D(s,t,u).
\]
Each unary transform sums to zero over its own block. The three-variable part $D$ sums to zero over any one block, because every one of its frequency sites is nonzero in every block. Thus $32\mid T$ would, after summing over one block of size eight, imply
\[
 B(t)+C(u)\equiv A(s)+C(u)\equiv A(s)+B(t)\equiv0\pmod4.
\]
But $A,B,C$ are odd at every argument, each being a sum of seven signs. The three pair congruences imply $2A(s)\equiv0\bmod4$, contradiction. The same amplitude-32 two-phase construction realizes this level as well. This closes both sides of the three-disjoint-cubic gap.
