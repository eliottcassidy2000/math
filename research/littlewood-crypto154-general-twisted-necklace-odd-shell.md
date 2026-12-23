# General twisted-necklace derivative law with odd shells

Ordered session 195/223 · directory 000154-matching-no-small-sdp (manifest-only scope). Extension of 153 from power-of-two lengths to every binary circle.

Write r=a u, a=2^s,u odd. T=R+e and z_j=(I+R)^j x+(I+R)^(j−1)e still satisfy z_j(Tx)=Rz_j(x). In F₂[t]/(t^r−1), set w=t+1 and H=(t^u−1)/(t+1). Since u is odd, H is coprime to w and squarefree. CRT splits V into F₂[t]/w^a and F₂[t]/H^a. The derivative Δ=t+1 is nilpotent on the first component and invertible on the second.

For 1≤j≤a, the marked nilpotent component is w^(j−1)+w^j V_w, cardinality 2^(a−j), while the H component is arbitrary, dimension a(u−1). For j>a the nilpotent component is zero, and the H component remains arbitrary. Thus every image fibre has size 2^min(j,a). Beyond the dyadic height a no more bits are lost: the odd shell is invertible.

Exact rotation fixed counts follow. For m=2^b v with v odd, define c=min(a,2^b), g=gcd(u,v). The H-component fixed space has dimension c(g−1), by gcd(t^m−1,H^a) and separability of t^u−1. When j≤a, the marked w-layer is fixed iff 2^b≥a−j+1; if this holds it contributes 2^(a−j) possibilities. Therefore
F_j(m)=0 if j≤a and 2^b<a−j+1;
F_j(m)=2^(a−j+c(g−1)) if j≤a and 2^b≥a−j+1;
F_j(m)=2^(c(g−1)) if j>a.
Möbius inversion over m|r converts these to exact orbit counts. This is an all-depth, all-circle counterpart to the previous purely dyadic law.

Example r=6, a=2,u=3. At depth1 the image comprises 32 words: fixed by R² are 2; fixed by R⁶ are 32; no odd period. Thus one orbit length2 and five length6. At depth2 there are16 words with fixed counts F(1)=1,F(2)=1,F(3)=4,F(6)=16: one fixed, one orbit length3 and two length6. Every deeper depth has this same cycle type and same 4-to-1 fibre, though the nilpotent marker changes at depth3. The 1/5 split inherited from r=6 moves through a 1+1+2 orbit structure, a concrete odd/even alternation.

Roots: Rule-90 Sierpiński nilpotent cascade, the old degree-two odd cycles vs cubic Moore axis, and CRT marked determinant gluing. This distinguishes loss of local binary information from persistence of odd-period memory. It concerns finite parity dynamics, not the absolute-value magnitudes of Gilbreath.