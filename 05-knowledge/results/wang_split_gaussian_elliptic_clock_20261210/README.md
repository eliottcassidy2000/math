# The split Paley II permanent sees a signed elliptic Frobenius trace

2026-12-10. **Proved.** This supplies the input to the [split eight-row permanent test](../wang_paley_ii_split_torus_four_regular_orbits_20261210.md) without enumerating a single projective orbit. The result is an exact comparison before reducing modulo the chosen prime; it does not assert a sign or an all-order Wang theorem.

## The Gaussian coordinate and its sign

Let q be an odd prime power, q−1=4m with m odd, and use the index-four subgroup of F_q^× for the split quotient. Let χ be the quadratic character, η either quartic character, extended by zero at zero, and H the fourth powers. The orbit input used in the linked test is

    T_11 = sum_{u in H} χ(u⁻¹−u),     x=2T_11+1.

Every u in H is a square; squaring also permutes H. So T_11 is the sum of χ(1−u) over H. Expanding the subgroup indicator over F_q^× yields

    4T_11 = −2 + J(η,χ) + J(η̄,χ),

using J(1,χ)=−1 and J(χ,χ)=−χ(−1)=−1. Thus x is Re J(η,χ), an integer. Pairing u and u⁻¹ in the original sum gives T_11 ≡ m−1 mod 4: the only fixed point is 1, with zero term, and each other pair contributes +2 or −2. Consequently

    x ≡ 2m−1 mod 8.

There is a separate exact elliptic reading. For E: v²=t³−t, its point trace a_q is minus the sum of χ(t)χ(t²−1). Setting s=t², the two roots at a nonzero square contribute 2η(s); there are no roots at a nonsquare, where η(s)+η̄(s)=0. We can write both contributions uniformly as η(s)+η̄(s), and χ(s−1)=χ(1−s). Hence

    a_q(E) = −J(η,χ)−J(η̄,χ) = −2x.

The companion entry y of the linked split quotient satisfies x²+y²=q **over the integers**, by squaring the exact two-by-two restriction of the conference quotient on the differences of the two square and two nonsquare orbit coordinates. Since q≡5 mod 8 it is not a square, so y≠0 over the integers and the other diagonal entry is −x. The two roles of the Gaussian coordinate are now separated: the norm fixes the size, the signed trace fixes the orbit input. The modular permanent may not be insensitive to the latter (P has odd terms).

## Classification of nonprime fields in the four-orbit prime-power sector

Suppose now m=ℓ^e, e≥1, for an odd prime ℓ, and q=p^f, f>1. Since q≡5 mod 8, f is odd and p≡5 mod 8. If p>5, then p−1=4ℓ^a, a≥1. The quotient (p^f−1)/(p−1) is an ℓ-power and has valuation v_ℓ(f) by odd-prime lifting the exponent. This would make it at most f, contradicting the geometric sum. Therefore p=5. If f has a proper divisor d>1, then ℓ divides 5^d−1 and (5^f−1)/(5^d−1) would likewise be an ℓ-power at most f/d, again impossible. Hence f is prime. Conversely every odd prime f for which (5^f−1)/4 is an odd prime power gives such a nonprime field. In that case 5 has exact order f modulo ℓ, so ℓ≡1 mod 2f.

Over F_5 the curve E has 8 points, including the point at infinity. Its Frobenius roots are −1±2i. The trace of Frobenius raised to the odd power f gives

    x_f+i y_f=(1+2i)^f,   up to conjugation for y_f,
    x_(f+2)=2x_(f+1)−5x_f,   x_0=x_1=1,

where the displayed recurrence uses the Gaussian real parts (the orbit application here is at odd f). This can also be read by raising the integral matrix [[1,−2],[2,1]], without diagonalizing or constructing F_(5^f). This is a genuinely two-coordinate recursion: reducing to signless squared data does not give the input of the permanent polynomial.

## Four certificates

Using the polynomial P from the linked split test, the residue of the full permanent is 4P(x_f) modulo ℓ in these examples. The companion y is nonzero modulo ℓ in each row.

| f | ℓ=(5^f−1)/4 | x_f | y_f | per(H) mod ℓ |
|---:|---:|---:|---:|---:|
| 3 | 31 | −11 | −2 | 11 |
| 7 | 19,531 | 29 | 278 | 11,381 |
| 11 | 12,207,031 | 6,469 | −2,642 | 5,885,186 |
| 13 | 305,175,781 | −8,839 | 33,802 | 185,070,259 |

In particular these certify the Paley II Hadamard permanent at orders 252, 156252, 97656252, and 2441406252. [Replay](replay.js) checks primality, the signed Gaussian recursion, the norm and sign congruence, and independently computes the eight-row quotient permanent by exact subset DP. This gives a short certificate rather than a description of the immense matrix.

For further f the work separates into two explicit tasks: find the factorization pattern of the base-5 repunit, and when that pattern qualifies, compare its prime with the degree-eight polynomial evaluated on the integral trace. No assertion is made that every eligible repunit prime passes this permanent test, or that a failed residue would imply an integer zero.
