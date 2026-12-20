# Four tetrahedra compute every rational shore resonance

This extends [Euclid's near-square phase calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/09e9f269aa636b2190c82a963d90070f27699e88/abstract-concepts/erdos-rectangular-page-spread-generic-half-density.md) for the shared #600/#1033 omission host. Let h,k≥1 be coprime, and b,c→∞ with hc−kb=e fixed. Except for the six offsets
```
e ∈ {0, h, −k, h−k, h+k, −h−k},
```
the proportion of apex counts needing spread three is exactly 1/2 in the limit. This holds even though the phases are confined to a proper subtorus. At e=0 and h≠k the limit is 1/2−1/(6hk); at h=k=1 it is 1/4. For aspect ratio b/c→2, exact locking gives 5/12, whereas 2c−b=2 gives 7/12. The formula below covers every exceptional offset.

## Phase law and tetrahedra

Write t=a/(bc), x=(a mod b)/b, y=(a mod c)/c. For a uniform apex count in one period, the limit phase law is Haar probability on hx−ky−et=0 mod 1. Indeed a character (j,u,v) has finite mean zero unless bc divides j+uc+vb. For large shores the number inside is O(b+c) so the only limiting characters with mean one satisfy (u,v)=l(h,−k), j=−le; coprimality eliminates extra parallel characters.

Use Euclid's open phase criterion for the first width-two band, A={0<t<min(x,y), x+y>1}. The other band is its simultaneous reflection, preserving the subtorus, so the limit sought is 1−2μ(A). The phase boundary has measure zero even on the square subtorus: the defining planes t=x, t=y, x+y=1 and the cube boundary do not contain a sheet, since h,k are strictly positive. The phase law therefore promotes the finite balanced-quota test.

Split A along x=y. In one half its bottom triangle has vertices (x,y)=(0,1),(1/2,1/2),(1,1), and its roof is t=x. The triangular wedge splits into two tetrahedra by the diagonal from the bottom middle vertex to the lifted (1,1). Their volumes are 1/12 and 1/24. The other half swaps x and y and has the same volumes. For the linear form L=hx−ky−et set
```
B=(h−k)/2, C=h−k, D=(h−k−e)/2, E=h−k−e.
```
The four knot multisets are (a,B,C,E) and (a,B,D,E), each at a=−k and a=h. Those a symbols denote a knot here, not the apex count.

## Closed formula including multiple knots

For each multiset K and each distinct knot q, let R_K(q) be the coefficient of (z−q)^(-2) in 1/∏_(s∈K)(z−s). For a simple knot it is zero. For a double knot with remaining knots r,s it is 1/[(q−r)(q−s)]. For a triple knot with remaining knot r it is −1/(q−r)^2. No quadruple knot occurs. Put P_2(q)={q}²−{q}+1/6. The exact spread-three density is
```
1/2 + sum over the four tetrahedra [6 volume(K) × Σ_q R_K(q) P_2(q)].
```

Proof of formula: the phase integral of the tetrahedron along the subtorus is its volume plus the sum of its nonzero Fourier integrals at frequencies nL. This holds for the sum of the tetrahedra by Fejér approximation of the Haar restriction since the boundary of their union has zero Haar mass; this avoids making any separate continuity assumption at the internal diagonal. The integral of exp(s L) over a tetrahedron is 6 volume times [exp(s z)]_K/s³, where brackets denote divided differences (derived by integrating over the barycentric coordinates, or by expanding the exponential and integrating each monomial; repeated knots follow by continuity). The divided difference is the sum of residues of exp(sz)/∏(z−q). At s=2πin exponentials at every knot are real because all knots are integers or half-integers. Pairing n and −n kills every odd power of s in the denominator. The sole survivor uses the coefficient R_K(q) and the kernel 1/(2πin)². Its sum is −P_2(q)/2 by two integrations of the Fourier series of the periodic quadratic. This gives the correction −3 volume × Σ R_K P_2 to μ(A), proving the formula.

Outside the listed offsets the only possible knotted collision is E=B at e=(h−k)/2. For h≠k this contribution cancels: C=2B, D=B/2, and (1/12)/(B−C)+(1/24)/(B−D)=0, after factoring out the common 1/(B−a). In all other off-list cases there are only simple knots. At e=0, h≠k, the repeated B terms cancel across a=−k,h, since those knots are symmetric about B. The repeated C terms give the displayed −1/(6hk). For the square substitution (1,1,0) the triple-knot version gives 1/4; (1,1,±1) and (1,1,±2) give 2/3 and 11/24, in agreement with the near-square law.

Three archive bridges: [cut coherence](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) distinguishes phase dependence from an actual count defect; [root perspectives](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) motivate separating the two tetrahedral charts; [cyclotomic clock versus cokernel](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc) motivates preserving multiplicity, not just whether a phase is present. This is not an unrestricted Erdős result.
