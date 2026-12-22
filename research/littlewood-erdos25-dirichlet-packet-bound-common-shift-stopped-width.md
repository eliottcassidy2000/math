# Erdős #25: replace packet divisor-cover price by an exact Dirichlet harmonic majorant

**Restricted arithmetic theorem for common shifted packets of unbounded depth.** Independently [our sharp fresh-prime tree cover law](https://github.com/eliottcassidy2000/math/blob/167b7edf0d6f5f3ba8c867134469556145bbc819/research/littlewood-erdos25-fresh-prime-tree-sharp-divisor-cover-price.md) and Hadamard's nested-sunflower law show that effective divisor-cover distortion grows approximately h/2. This note bypasses that distortion for a natural arithmetic family, using the classical multiplicative measure underlying [Davenport and Erdős's 1936 theorem](https://www.renyi.hu/~p_erdos/1936-04.pdf).

## Uniform packet majorant, even with arbitrarily many rows

For any finite family of positive moduli b_i let β be the Haar mass of their union of zero-residue cylinders. For any nonnegative common integer shift t<min_i b_i, activate the row k≡t mod b_i only at k≥b_i. Uniformly in the family, its moduli, its shift and X≥2,
    Σ_(k≤X, any activated shifted hit) 1/k ≤ e(1+log X) β.

Proof. At any such hit, y=k−t is positive (activation and t<min b_i) and y≤X is a multiple of some b_i. Also 1/k≤1/y. Set s=1+1/log X. For y≤X, y^(s−1)≤e, so the harmonic sum is ≤e Σ_(y multiple of some b_i) y^(−s).
The normalized probability measure on positive integers proportional to y^(−s) has independent prime valuations with P(v_p≥a)=p^(−sa). The corresponding Haar divisibility valuations have P(v_p≥a)=p^(−a). A monotone coupling and the increasing nature of a union of divisibility events give probability at s no greater than β. Finally ζ(s)≤1+1/(s−1)=1+log X by the integral comparison. This proves the stated uniform bound without a Tauberian step and without any fractional-cover cost. The same proof works for t=0. For t<0 with |t|≤min_i b_i, use y=k−t≤2k and y≤2X, giving an absolute factor at most 2e(1+log(2X)).

## Apply to shared-core stopped width

Use Heraclitus's setting: finite packets j, shared core A_j of modulus g_j and representative a_j in [0,g_j), outside moduli b_ji supported on primes disjoint from the shared coordinates; outside each prime is used by at most D packets. Assume that in the quotient k=(n−a_j)/g_j all congruences in packet j have a common integer representative t_j with 0≤t_j<min_i b_ji. This is satisfied by actual zero-residue packets with shared representative 0, and many others by choosing the full residues a_j+g_j t_j modulo g_j b_ji. The quotient activation k≥b_ji is automatic from n≥g_j b_ji.

Let β_j(N) be the Haar union of the quotient rows with physical modulus >N. These weights tend to zero for each finite packet and β_j(N)≤β_j(0). Conditional on the shared coordinates, different packet events have read-D dependence, so divergence of Σ_j 1[A_j]β_j(0) implies infinitely many full hits a.s., by the same generalized Hölder argument as Heraclitus. Thus on finite-W points the sum is finite, and the tail load S_N=Σ_j1[A_j]β_j(N) tends to zero.

Assume, as before, almost every finite-W Haar point lies in a periodic screen B on which the local core inclusion width ω has finite integral J_B. Stop at maximal heavy ancestral load >ε, now using the weights β_j(N). For heavy packets the activated ancestor estimate is unchanged:
    limsup_X heavy on B ≤ ∫_B ω 1[S_N>ε].
For light packets the finite Dilworth argument yields Σ_light1[A_j]β_j(N)≤εω. A packet compatible with B has μ(B∩A_j)≥μ(A_j)/M, so Σ_light compatible β_j(N)/g_j≤M ε J_B.

For n in A_j, n=g_j k+a_j. At a physical activated hit, k≥b_ji, 1/n≤1/(g_j k). Apply the uniform shifted-packet bound at X (or floor(X/g_j), which is no larger). Thus, normalized by H_X, its light cost is ≤ e(1+log X)/H_X times β_j(N)/g_j. Summing over compatible light packets gives limsup light cost ≤ e M ε J_B, with no assumption on divisor-cover distortion. The same screen estimate therefore proves V=W by finite-prefix comparison, sending N→∞, then K→∞ at fixed original screen period M, then ε→0 and k→∞, or fixing the refined period and sending ε→0 before K. This is a full multiplicity theorem for the stated class.

## Strict separation from raw and fractional cover load

On the even core g=2,a=0, construct countably many fresh-prime tree packets with all quotient residues zero, disjoint prime sets, and root primes p_j with Σ1/p_j=∞. Reserve a divergent supply of unused primes for subtrees. By the sharp tree ratio, choose each height sufficiently large and then a finite tree such that its exact fractional divisor-cover optimum is λ_j=1/p_j while β_j≤2^(−j−2). Thus Σλ_j=∞ and every packet's raw row sum is at least λ_j, so both original raw and effective cover loads diverge on every even address. Nevertheless Σβ_j≤1/4, so only finitely many finite packets hit almost surely on the even core. The new majorant proves full rigidity; the Haar survivor mass is at least 7/8. The all-zero specialization's ordinary logarithmic survivor density is independently classical by Davenport–Erdős; the new point is a uniform packet-level majorant that can be inserted into arbitrary legal shared-core screens and common translated packets. No unrestricted #25 claim.

The construction can use nonzero common representative t_j=1 on some packets: every outside row then has residue 1 in the quotient, still satisfies activation t_j<min b_ji, and the Haar probabilities are unchanged by translation. It does not follow from the zero-residue theorem on a single global shift when different packets choose different representatives and different core cylinders.

## Archive perspectives

The [fresh-prime tree depth-law note](https://github.com/eliottcassidy2000/math/blob/167b7edf0d6f5f3ba8c867134469556145bbc819/research/littlewood-erdos25-fresh-prime-tree-sharp-divisor-cover-price.md) links the October paid guard residue tree, September Berggren literal ancestry, and December CRT tree terminal hazard. Here the alternative multiplicative probability comes from the actual integer order, not the combinatorial covering recurrence. It preserves exact activation and conditions on the named shared coordinate before pricing the outside packet, in the spirit of the earlier Hardy–Littlewood harmonic height programme.
