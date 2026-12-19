# A sharp universal positivity radius for the Pollock split-center chart

This follows [Shannon's raw-height transport](shannon-pollock-square-hexagon-raw-height-transport.md) and the square/hexagonal chart work. Given integer a>0 and x≡y (mod 2), the shifted index packet is (a+x,a−x,3a+y,3a−y). Put Q=x²+3y².

**Theorem.** Every represented Q<4a² can be transported to a packet with all four shifted indices strictly positive by the integral hexagonal symmetry on the same-parity lattice. The radius is sharp even if *all* integral representations are allowed: at a=2^j, Q=4a² has no strictly positive packet.

Indeed, R(x,y)=((x−3y)/2,(x+y)/2) preserves the same-parity lattice, since the difference of its two coordinates is −2y. In (x,√3 y) coordinates it rotates by 60 degrees. Within 30 degrees of the vertical axis is some representative, so |x'|≤√Q/2<a. Independently |y'|≤√(Q/3)<2a/√3<3a. First moment stays 8a; third moment stays 56a³+6aQ. Thus so do tetrahedral and octahedral sums in the shifted-index chart (the polynomials are (t³−t)/6 and (2t³+t)/3). Strict positivity here is for t, so a shifted index t=1 may give a zero tetrahedral term (allowed as an omitted summand); distinctness is not claimed.

For sharpness at a=2^j, if 16 divides x²+3y² then both x and y are even: mod 4 they have the same parity, and odd squares mod 16 are 1 or 9, whose weighted sums are 4 or 12. Iterate division by four back to x²+3y²=4, where the only options are (±2,0),(±1,±1). Hence every representation on the boundary has |x|=a or 2a. This is a local infinite family of sharp failures for this chart, not for Pollock.

There is a simple second cut: if Q≥28a² then strict positivity is impossible for this chart at *any* orientation, since |x|<a and |y|<3a would imply Q<28a². Between the two radii, the arithmetic distribution of angles, rather than the phase mark alone, matters. For a fixed shell, take a representative with x,y≥0 by sign reflections and let α range over its angles in the first quadrant. The exact admissible angular interval is the subset where cos α<a/√Q and sin α<3√3 a/√Q. This quantifies where the split-prime orientation compiler has to do actual work.
