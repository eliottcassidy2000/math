# One elliptic curve reads both Paley II tori

2026-12-10. **Theorem and exact certificates, not general Wang nonvanishing.** Following the [split signed trace](../wang_split_gaussian_elliptic_clock_20261210/README.md) and [nonsplit four-row formula](../wang_hadamard_permanent_orbit_compression_20261210/PALEY-II.md), the two torus tests use complementary coordinates of the same Gaussian integer. This gives an all-depth power-subgroup sieve for the nonsplit test and exact certificates without constructing the large Hadamard matrices.

## 1. Read the other coordinate

Let q≡1 mod 4 be a prime power. Put J=J(η,χ)=X+iY for a quartic character η and the quadratic character χ over F_q, with characters zero at zero. The split index-four orbit reading is X as in the earlier note when (q−1)/4 is odd; more generally X=−a_q(E)/2 for E:v²=t³−t, with no split-prime assumption. Indeed the change s=t² in the elliptic character sum gives a_q=−J−conj(J). The usual elementary Gauss-sum product J=G(η)G(χ)/G(ηχ) gives X²+Y²=q: all three characters are nontrivial, and each Gauss sum has magnitude √q by additive character orthogonality.

For the nonsplit two-orbit quotient of the conference matrix, take an F_q-basis (1,√d) with d nonsquare. Let H be the odd subgroup of the norm-one torus, so |H|=(q+1)/2. G acts freely projectively. The upper diagonal entry a is the sum of χ of the √d-coordinates of the members of H (with the row representative (1,0)). It can be read on the Cayley chart

    g(t)=(1+t√d)/(1−t√d),    t ∈ F_q.

This covers the norm-one torus except −1, which is not in H. Put z=1+t√d. Since g=z/z^q, its (q+1)/2 power equals χ(N(z)). Thus g belongs to H iff χ(1−dt²)=1, and its √d-coordinate is 2t/(1−dt²). It follows that

    a = χ(2)/2 · Σ_t χ(t) χ(1−dt²).

Here the unweighted sum Σχ(t) vanishes. As in the split calculation, set s=t² and then substitute u=ds to get

    Σ_t χ(t)χ(1−dt²)
       = η(d)⁻¹ J + η̄(d)⁻¹ conj(J).

Because d is nonsquare, η(d)=±i. Consequently a²=Y². The equal-size quotient is symmetric, squares to qI, and has odd off-diagonal entry b (every summand there is ±1), so its other diagonal is −a, and b²=q−a²=X². Neither the choice of nonsquare nor the axis signs affect these two squares.

Thus for q+1=2ℓ^e, the full permanent has the congruence

    per(Hadamard) ≡ 8 [3−(X²−1)²] mod ℓ.

This proves an exact elliptic interpretation of the earlier nonsplit formula for every input in its two-orbit sector. The arithmetic axis that enters the nonsplit *diagonal* is the one invisible to the elliptic trace; the *off-diagonal magnitude* is what reappears in the permanent.

## 2. The two tori impose different extension arithmetic

Write q=p^f. If q+1=2ℓ^e and f=2^s d with d odd, put P=p^(2^s). If d>1, P+1 is 2ℓ^a for some a≥1 (since p is odd and P+1≥4, the alternative a=0 is impossible). Then (P^d+1)/(P+1) is an ℓ-power, and odd-prime lifting-the-exponent bounds it by d. But the geometric quotient (P^d+1)/(P+1) is larger than d for P≥3, d≥3, a contradiction. So f=2^s. Together with the split theorem, proper extension degrees are therefore odd prime degrees in characteristic 5 on the split side, and powers of two on the nonsplit side.

If p≡1 mod 4, choose p=u²+v², u odd and v even, and set X+iY=(u+iv)^(2^s) for s≥1. This gives the correct squared coordinates: the elliptic trace at p is −2 times an odd integer (all four 2-torsion points are rational), so its Gaussian norm p fixes the real and imaginary axes up to signs by unique factorization. Passing to an even extension removes the overall sign; conjugation is harmless. This realizes the nonsplit test with s Gaussian squarings. If p≡3 mod 4, the trace over F_p is zero by the t,−t pairing, and the two Frobenius roots are ±i√p. At even f we get X²=q, giving residue −8 modulo ℓ, independently rederiving the inert sector.

## 3. An all-depth power fence for blindness

In the proper-extension case ord_ℓ(p)=2^(s+1) because p^(2^s)≡−1. Thus ℓ≡1 mod 2^(s+1) and i has two images in F_ℓ. In the split-base case p≡1 mod 4, write w for the reduction of X+iY in one of them. Its other reduction is −w⁻¹ since the norm is −1. As X=(w−w⁻¹)/2, the quartic blindness equation X⁴−2X²−2=0 becomes

    w⁸−12w⁶−10w⁴−12w²+1=0.

The additional constraint is that w is already a 2^s-th power. With z=w² and R(z)=z⁴−12z³−10z²−12z+1, a sufficient all-order nonvanishing certificate is therefore

    gcd(R(z), z^((ℓ−1)/2^(s+1))−1)=1    in F_ℓ[z].

The gcd can be computed inside the four-dimensional quotient by R, so the exponent does not determine matrix size. Conversely a common root gives a compatible **local Gaussian** obstruction: choose w in the 2^s-power subgroup with w²=z, take the two components w and −1/w (both are 2^s-powers), and take roots in those components. Their product raised to 2^s is −1. This converse is not a global prime-field realization. The exact real coordinate of the actual p still has to hit the forbidden root.

The bare octic roots and those that are squares/fourth powers number (8,4,0) at 97, (8,4,4) at 409, and (8,0,0) at 937. Thus keeping the phase lift actually removes possibilities, but does not always erase them. At 97 the obstruction disappears at the second level; at 937 already the first squaring removes it. These are local examples, not claims of Paley field sizes on these rails.

There is an exact 24 constraint on the local blind primes here. For ℓ≡1 mod 4, ℓ>3, blindness needs t=X²−1 with t²=3 and Y²=−2−t=−(t+1)²/2. Thus both 2 and 3 must be quadratic residues, forcing ℓ≡1 mod 24. Once this holds, the remaining local test is whether either of 1±√3 is a square (equivalently both since their product is −2), followed by the depth fence. That makes the two layers genuinely distinct.

## 4. Exact checks

For q=p^(2^s) and ℓ=(q+1)/2 prime, the residues for (p,s)=(5,1),(5,2),(29,1),(101,1),(13,2),(17,2),(29,2) are respectively 6,59,83,2846,11425,36568,53848 at ℓ=13,313,421,5101,14281,41761,353641. Largest certified order here: 1,414,564. [Replay](replay.js) checks these via independent four-row subset permanents and checks the torus/elliptic identities directly over F_25 and F_625.

The remaining issue is absolute nonvanishing on actual global inputs that pass local blindness and for general Paley orders outside either small-orbit sector. This turns one nonlinear modular step into a comparison of two exact descriptions of the same phase, not a proof of nonvanishing in those remaining sectors.
