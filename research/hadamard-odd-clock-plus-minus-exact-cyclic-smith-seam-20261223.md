# Pass216 — odd-clock plus/minus lattices differ by one cyclic register
Roots: complementary Cauchy parity marginals, CRT second blind trade, complementary Gram repair. Pure mathematics.

Let n odd, connected offset graph G_D, p odd (wild or tame), k=|D|. Reverse labels on one shore, yielding symmetric Hankel B_(x,y)=1[-x-y∈D] (multiplicities allowed). Over Z_p, split symmetric and antisymmetric shore vectors using factor 2 invertible. Laplacian blocks C+=kI−B (one free constant direction) and C-=kI+B (invertible). Put V=Z_p^n, A=augmentation lattice sum=0, C=constant line, Q=V/C. Set K+=A/C+V, K-=V/C-V, so full p-critical group K+⊕K-. 

Translation S satisfies BS=S^-1 B. Therefore J=S−S^-1 anticommutes with B, interchanging C±. Since n odd, S+I has determinant 2 (a unit), and S−I has kernel C and image A. Thus J gives an INTEGRAL isomorphism Q→A. Let H±=A/C±A. It follows H−≅Q/C+Q and H+≅Q/C−Q, with C± on Q denoting induced maps.

Four exact sequences are forced:
0→C_(n)[p]→H+→K+→0,
0→K+→H−→C_(n)[p]→0,
0→H−→K−→C_(2k)[p]→0,
0→C_(2k)[p]→K−→H+→0.
Here [p] means the p-primary cyclic part. First sequence: C+V/C+A≅V/(A+C)≅Z_p/n since ker C+=C. Second: A embeds into Q with quotient Z_p/n; C+Q lands in A and equals C+V there, giving K+. Last two: C− on V/A or C is multiplication 2k, and C− injective.

If p∤k, collapse the last two: **each of K+ and K− is the other's complement up to exactly one cyclic register C_n**, with both 0→C_n→K−→K+→0 and 0→K+→K−→C_n→0. At every Smith depth j their number of factors of order at least p^j differs by 0 or1 (K− larger), since quotienting by a cyclic kernel induces a surjection on the successive p-layer with cyclic kernel. The sum of all these differences is v_p(n). Thus an odd wild clock may fail a literal doubled group, but the failure is constrained to a single named cyclic channel across ALL depths. This is a direct integral refinement of determinant equality and explains why pass212 can have offset exponents a−1 and a+1 without uncontrolled defects. For p|k keep all four displayed exact sequences instead of erasing the nonprimitive anchor.

This is a genuine two-lattice comparison: the polynomial matrix J transports the actual groups and the exact residual index is n, not an approximation or a heuristic analogue of shtukas.
