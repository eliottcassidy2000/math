# Two fresh wheel primes share one named short-offset interaction

The [one-prime refinement law](https://github.com/eliottcassidy2000/math/blob/81c4b3c4b55b61acf79423752c872454ad5bebed/research/gilbreath-wheel-single-prime-refinement-rare-jump-law.md) describes negative jumps caused by deleting a short offset. Subtract both single-prime changes from the joint change. The remaining interaction has **positive** rare jumps: a common deleted offset must be added back once. This is an exact two-prime overlap, not a theorem on consecutive prime gaps.

Fix R and a mod R, let ρ(h)=R/φ(R) times the indicator of (a+h,R)=1, and choose distinct fresh primes p,q, neither dividing R. Marks b mod p and c mod q, uniformly independent, mean that the new length is −b mod p and −c mod q. Write M for the joint harmonic constant minus the two single-refinement constants plus the old constant (all with the appropriate marked length). Both conditional means E_b M and E_c M vanish exactly, by the one-prime mean law. Then, as min(p,q)→∞ with no restriction on their ratio,

    pq E[M²] → Σ_(h≥2) ρ(h)²/h²;
    pq E[F(M)] → Σ_(h≥2) F(ρ(h)/h)

for every bounded continuous F that vanishes near zero. Thus two independent fresh wheels have a mixed second moment of order 1/(pq), but the mixed interaction is concentrated in exactly the named CRT fibers containing short offsets.

## Shared bucket formula

For a modulus d coprime to R and 0≤s<d put u_d(s)=ρ(s)/s if s≥2, and 0 otherwise. Define T_d(s) to be the constant after subtracting log H/d from the partial harmonic sum over h in the bucket h≡s mod d, h≥2, h≤H. As in the one-prime proof,

    d T_d(s) = d u_d(s) − log d + E_d(s),   E_d(s)=O_R(1).

Indeed the later terms are a shift of a bounded, period-R sequence of mean one, so their harmonic residual is uniformly bounded. Write D for the old constant with +log 2 restored. Multiply the two centered deletion factors (1−p·1[h≡b])/(p−1) and (1−q·1[h≡c])/(q−1) inside the harmonic cutoff. For s the CRT lift of (b,c), this gives exactly

    M = [D − p T_p(b) − q T_q(c) + pq T_pq(s)]/[(p−1)(q−1)].

The log d terms cancel. Thus uniformly M=(pq/[(p−1)(q−1)])·[u_pq(s)−u_p(b)/q−u_q(c)/p+O_R(1/(pq))]. The difference from u_pq(s) tends uniformly to zero. Outside a fixed initial range of s, u_pq(s) is too small to meet the support of F. This proves the rare-jump limit, including the positive sign.

For the second moment use unnormalized ℓ² on the pq residue pairs. The norm of u_pq is bounded and its square tends to the claimed sum. The norm of u_p(b)/q is O_R(q^(-1/2)), and that of u_q(c)/p is O_R(p^(-1/2)); the bounded residual is O_R((pq)^(-1/2)). Hence the difference between M and the shared bucket tends to zero in this norm, proving the second-moment limit. The factor q from repeating an old p-bucket is essential: before that repetition is charged, an independent-rail calculation would miss the joint CRT lift.

This is the same gluing operation as retaining the common end sign or the named shared child in a Gilbreath transport bound: subtract standalone readings, then keep precisely the interaction on their common offset.
