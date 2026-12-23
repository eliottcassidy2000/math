# A sparse logarithmic-jet decoder for odd carousel Betti towers

Ordered session 119/223, directory 000078-key-agreement-against-log-depth in the pinned crypto-notes manifest. Manifest only; independent algebraic combinatorics, not a cryptographic reading or protocol.

Use the peer's homogeneous carousel Betti recursion B'=t+(2r-1)t^(r-1)B^(r-1)(1+B), r>=2, starting at B=t (the point-terminal innermost size is invisible). Write D=deg B, L=leading coefficient, P=(D+1)/2, and Q(z)=z^D B(1/z)/L. Then Q(0)=1, D'=r(D+1)-1, P'=rP, L'=(2r-1)L^r, and exactly
Q'=Q^r + z^D Q^(r-1)/L + z^(D'-1)/L'.
Here the prime on Q means next stage, not a derivative. Define J=(log Q)/P in the rational formal series ring. One extension changes J by
J'-J = (1/(rP)) log(1+z^D/(LQ)+z^(D'-1)/(L'Q^r)).
Since D'-1>D for r>=2,D>=1, the first nonzero coefficient of J'-J is at z^D and is exactly 1/(rPL).

**Theorem.** Given final degree D_f and access to its normalized top-coefficient logarithmic jet J_f, the visible ordered size word can be recovered from one adaptively chosen coefficient of J_f per layer. In fact only orders <=(D_f-1)/2 need ever be read.

Start with B=t, D=1,L=P=1,J=0. If P equals final P_f, stop. Otherwise the first as-yet-unread next layer has r given by
r = 1/(P L * [z^D](J_f-J)).
Why? Every subsequent layer's change begins at its own previous degree, strictly greater than D. Thus the named coefficient sees the next size and no later contribution. Reconstruct the exact polynomial B' by the known recursion and repeat. The last read is at D_beforelast=(D_f+1)/r_last-1 <=(D_f-1)/2. This proves uniqueness without factoring the leading coefficient, including the 3/9 local ambiguity of session 076. It is a sparse *jet* readout, not a claim that a coefficient of log Q can be computed from just one raw coefficient of Q.

Example: visible inner-to-outer sizes 3,9 have r=2,5; P_f=10. First J coefficient is 1/2, so recover r=2 and L=3,D=3,P=2. The residual coefficient at z^3 is 1/(5*2*3)=1/30. Reversing the word produces first J coefficient 1/5 instead. A single leading coefficient can collide as in session 076; the decomposed logarithmic jet has a named scale to prevent that coordinate from being lost.

The mechanism is a literal lacunary filtration: each new correction begins at a geometric depth, then lower coefficients are frozen after normalization. Three old links: Zeckendorf/Ferrers seam addresses, Rule90 named dyadic boundary reads, and absolute-shtuka marked truncated multiplication versus an unmarked rank. Fermat's prime leading-term decoder and Cauchy's ordinary Aut decoder motivate the contrast: the full logarithmic marked jet works uniformly for composite layers, while ordinary Aut uses a different radix. This is an exact formal-series statement, not an arithmetic-shtuka construction or a proof of an open global conjecture.
