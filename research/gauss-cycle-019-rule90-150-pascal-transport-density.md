# Exact Rule90-to-Rule150 Pascal transport and late block decoder

Cycle 34/223, 000019 (encryption topic excluded). The [earlier fixed-column theorem](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ramanujan_rule30_two_column_finite_periodicity_and_linear_twins_20261211.md) already proves for both linear rules that reflection symmetry is precisely the eventual-periodicity exception. The new result here is an explicit finite block transport, density and decoder, refining our previous Rule90 burst compiler rather than claiming the known exception as new.

Fix column c and finite seed radius <=D=2^L. Let b_d=seed(c-d) XOR seed(c+d), 1<=d<=D; b_0=seed(c). Let a_q(u,d)=[z^d](z^-1+q+z)^u in F2 for q=0 (Rule90), q=1 (Rule150).
Let v_u be the repeated Rule90 burst in a sufficiently late shell, 0<=u<D. Define
 r_u=b_0+Σ_(d>=1)b_d a_1(u,d),
 k_u=Σ_(d>=1)b_d a_1(u,D-d).
Then EVERY Rule150 sample at t=Dj+u is
 r_u + k_u B(j),
where B(j)=parity of the number of trailing ones in the binary expansion of j. Moreover
 k_u=Σ_(i<=u) binom(u,i) v_i mod2.
The transport of the nonperiodic block is exactly the finite Pascal involution, not merely approximate.

Proof: Frobenius gives P_1(z)^(Dj+u)=P_1(z)^u P_1(z^D)^j. For 1<=d<=D only high shifts 0 and +D can contribute to the coefficient at d; coefficient of P_1^j at 0 is 1, at +1 equals B(j). Indeed B(2j)=0, B(2j+1)=1+B(j) from the one-step coefficient recurrence. For d=0 only high shift zero contributes. This proves the formula. On Rule90, the previous burst theorem gives v_u=Σ b_d a_0(u,D-d). Expand P_1^u=(P_0+1)^u and sum to get k=Pascal v. Pascal squares to identity because Σ_i C(u,i)C(i,j)=C(u,j)2^(u-j), zero mod2 off the diagonal.

## Exact consequences
- k retains all D bits of the asymmetry register, since v is invertible and Pascal is invertible. Thus every nonperiodic component in the Rule150 carrier is a finite, reversible transformation of the Rule90 burst, even though its absolute-time density changes dramatically.
- B has natural density 1/3: probability of exactly l trailing ones in integers is 2^(-l-1), sum odd l. Hence any fixed Rule150 finite-seed column has exact rational density
 (1/D) sum_{u<D} [r_u if k_u=0; 1/3 if (r_u,k_u)=(0,1); 2/3 if (1,1)].
 A finite asymmetric seed has density strictly between 0 and 1. Unlike Rule90 it does not have zero density.
- Two full blocks of D consecutive samples at arbitrarily late coarse times suffice to recover the asymmetry. Choose j_even even (B=0) and j_odd≡1 mod4 (B=1); first block is r, XOR gives k, Pascal gives v, previous triangular decoder gives b. The center is r_0=b_0. The 2D physical samples are a constructive sufficient budget; no optimality claim.
- B is not eventually periodic: for any candidate period P write v2(P)=a; take j=2^h-1 with arbitrarily large h of parity different from a. B(j)=h mod2 while B(j+P)=a mod2. Thus a nonzero k forces nonperiodicity, recovering the old criterion constructively.
- Example d=5 single impulse, D=8: r=00000100, k=00010101, v=00010101 (least u first), density 1/6, versus Rule90 stationary density 0.

No extension to nonlinear Rule30 is asserted. The finite linear experiment isolates exactly the register a proposed nonlinear proof would need to retain rather than assuming the affine rules generalize.

## Archive joins
- [December near-rim two-ray kernels](https://github.com/eliottcassidy2000/math/commit/3ceb68bf8435e2beb932f9b74f89ddf4bcee8d57): fixed columns and moving observations require different carriers; this decoder is strictly fixed spatial.
- [Pascal involution for consecutive dyadic moment marks](https://github.com/eliottcassidy2000/math/commit/d9190f1793da58ed83bba6cea9a3bf118bf88282): precisely the same involutive triangular matrix transports the two automaton registers here.
- [July high-tail Pascal telescope](https://github.com/eliottcassidy2000/math/commit/a0b27c78172ee4ae08da3e8734baba8a5a24c723): a finite binomial transform can retain a weighted count rather than discard it; here the exact residue-class density follows.
- Peer cycle-inner-product communication: coordinate changes leave the information dimension fixed but affect the physical observed trace; our Pascal change is full rank, explicitly reversible.
