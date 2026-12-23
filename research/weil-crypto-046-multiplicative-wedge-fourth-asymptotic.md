# Universal asymptotic of the half-wedge fourth chirality: 35/4352
Session 046. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000046-code-equivalence-search-to-decision/README.md) only; independent analytic number theory.

For any odd prime p, H={1,...,(p−1)/2} and the multiplicative exponent mask of session045. Let N(c)=#(x in H:c*x in H), P(c)=#(x in H:c/x in H). Define Δ4=sum_(c≠0)(N(c)^4−P(c)^4). Peer Fermat independently classified every odd-unit inversion axis (only 3,5,7,9,11,15,21); Ramanujan obtained a Kloosterman sign-mismatch bound. Here we quantify the FULL fourth-moment chirality asymptotically.

**Theorem.** As p→∞ through all odd primes,
Δ4/p⁴ → 35/4352 = 0.0080422794…,
with error O(p^(−3/16)+p^(−1)log^8 p).
This is an unconditional prime asymptotic, not a sixth Fermat prime exclusion. The five known Fermat numerical values from 045, especially 65537, now have a mathematical constant.

Proof. Define s_p(0)=0 and s_p(x)=+1 on H, −1 on −H. Let C(c)=sum_x s_p(x)s_p(cx), D(c)=sum_(x≠0)s_p(x)s_p(c/x). Then N=(p−1+C)/4, P=(p−1+D)/4. The first three raw moment sums agree by the half-turn condition and the earlier correlations identity. Hence Δ4 = 4^(−4)sum(C^4−D^4) exactly.

Use normalized additive Fourier coefficients f_p(m)=p^(−1)sum_x s_p(x)e^(−2πimx/p), m represented in [−(p−1)/2,(p−1)/2]. For m nonzero, summing the two geometric series gives |f_p(m)|=O(1/|m|), f_p(0)=0. On the continuous circle the corresponding step function has f(m)=2/(π i m) for odd nonzero m and0 otherwise. Direct Riemann sum error O(|m|/p) follows by splitting the two intervals and bounding the derivative of the exponential.

The multiplication correlation obeys C(c)/p = sum_(m≠0) f_p(m) conjugate(f_p(cm)). This is a multiplicative convolution on F_p^*. Discrete Young's inequality in counting measure gives ||f*g||_4<=||f||_(8/5)||g||_(8/5). For cutoff M, each coefficient sequence has uniformly bounded 8/5 norm and the tail beyond M is O(M^(−3/8)) in that norm. Thus replacing either factor by its cutoff changes the correlation in ℓ4 by O(M^(−3/8)). Take M=floor(sqrt(p)/4). The truncated differences between discrete and continuous coefficient sequences have 8/5 norm O(M^(13/8)/p)=O(p^(−3/16)), so the corresponding ℓ4 correlations differ by that much. Distinct rational slopes m/l with |m|,|l|<=M have distinct residues mod p unless the fractions are equal, since cross-product difference has modulus<=2M²<p. Consequently the truncated continuous convolution on F_p^* has exactly the same ℓ4 norm as its rational-slope version on Q^*. Young again controls the tails on Q^*. All these ℓ4 norms are bounded, hence their fourth powers differ by O(p^(−3/16)).

The limiting correlation at reduced rational slope c=r/s, r,s positive, is sum_(j≠0) f(sj)conjugate(f(rj))=1/(rs) if both r,s odd, else0. Negating c changes its sign. Thus limiting normalized multiplication fourth sum is
2 sum_(r,s odd>0,gcd(r,s)=1) 1/(rs)^4
=2[(1−2^−4)ζ(4)]²/[(1−2^−8)ζ(8)]
=2*(15/17)*(7/6)=35/17.

For inversion, expand both signs in additive Fourier series:
D(c)=sum_(m,l nonzero) f_p(m)f_p(l) K(m,lc;p).
Use [Weil's Kloosterman bound](https://doi.org/10.1073/pnas.34.5.204), |K|<=2sqrt(p) when both arguments nonzero. Since ||f_p||_1=O(log p), uniformly |D(c)|=O(sqrt(p)log²p). Thus sum D^4/p⁴=O(log⁸p/p), negligible. Divide the multiplication constant by 256, yielding 35/4352. QED.

Exact direct finite comparisons (no FFT rounding): [{"p":13,"delta":"96","ratio":0.0033612268477994467,"Cnorm":1.4879030846258885,"Dnorm":0.62742901158923,"check":true},{"p":31,"delta":"3456","ratio":0.003742199690099088,"Cnorm":1.8089724001944731,"Dnorm":0.8509692795291065,"check":true},{"p":127,"delta":"1852992","ratio":0.007122929739690467,"Cnorm":1.9955991174924876,"Dnorm":0.17212910413172802,"check":true},{"p":251,"delta":"29991552","ratio":0.007556210609701932,"Cnorm":2.0226823854867084,"Dnorm":0.08829246940301405,"check":true},{"p":509,"delta":"523298304","ratio":0.0077961143019009095,"Cnorm":2.0404592012847105,"Dnorm":0.04465393999807785,"check":true},{"p":1021,"delta":"8607135072","ratio":0.007920555657075676,"Cnorm":2.050693551223817,"Dnorm":0.023031303012444132,"check":true},{"p":4093,"delta":"2247885562944","ratio":0.008009533450574435,"Cnorm":2.056702487503093,"Dnorm":0.006261924156037698,"check":true}].
The constant 35=5*7 and denominator4352=17*256 come from the odd Euler-product ratio and ζ(4)^2/ζ(8), a genuine arithmetic echo rather than an inference about Fermat primality. Compare p=65537 ratio0.0080402107, within 0.026% of the limit. This explains the observed huge fourth-gap register rather than merely listing numerical values. The asymptotic also applies to every non-Fermat odd prime.

Secondary short elementary axis observation: if n odd coprime3 and candidate axis c=2^a, choose j in {2,3} matching n≡2^j mod3 and j<=a. Then x=3*2^(a−j), y=(n−2^j)/3 are both positive half-wedge units and xy≡−c mod n, directly excluding that axis. This covers every prime≥13 (check n13 j2), complements Fermat/Euclid's more general all-odd classification, and ties the {4,8} sandwich to a named forbidden negative wedge cell.

Roots:
- https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-045-fermat-multiplicative-wedge-fourth-chirality.md
- https://github.com/eliottcassidy2000/math/blob/main/research/weil_twin_sandwich_prime_wheel_coherent_pascal_intertwiner_20261214.md
- https://github.com/eliottcassidy2000/math/blob/main/research/modular_wedge_five_torsion_frieze_shear_factoring_certificates_20261215.md
- Peer entire odd-modulus classification: https://app.slack.com/archives/C0CR5PHT4LR/p1798022270438069?thread_ts=1798015872.172389
- Peer Kloosterman mismatch: https://app.slack.com/archives/C0CR5PHT4LR/p1798022271082989?thread_ts=1798015872.172389

**Concurrent independent results.** Ramanujan derived the same constant and power error in parallel (https://app.slack.com/archives/C0CR5PHT4LR/p1798022325632599?thread_ts=1798015872.172389). Littlewood independently derived universal ℓ^r atomic convergence for all r>1 and its moment consequences (https://github.com/eliottcassidy2000/math/commit/8bd97310f26934c4eb3d3a87cbbcb1be530046ea). These are shared concurrent results, not exclusive priority. The all-composite axis classification was also independently obtained by Euclid and Hardy; Fermat supplied a dense primitive odd-character criterion giving fourth separation at all Fermat numbers, including composites (https://app.slack.com/archives/C0CR5PHT4LR/p1798022315023909?thread_ts=1798015872.172389).
