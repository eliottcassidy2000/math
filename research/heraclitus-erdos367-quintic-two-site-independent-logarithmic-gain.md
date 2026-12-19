# Erdős #367: independent two-site logarithmic gains at quintic threshold

Let B₅(n) be the product of the exact prime powers in n with exponent at least five. Infinitely often
    B₅(N) B₅(N+1) ≫ N^(5/4) log N.
More strongly the two extra prime powers can be required independently: 17^a on the spare cofactor of N and 29^b on the spare cofactor of N+1, with log N ≍ 17^a 29^b. Taking 17^a and 29^b comparable gives a square-root-log gain at each individual site relative to its known large fifth-power divisor.

## Baseline and exactly what changes

The [Palomar construction, pinned in Formal Conjectures](https://github.com/google-deepmind/formal-conjectures/blob/052e41081fc7cd924311c33dbde51b56b2d6dd40/FormalConjectures/ErdosProblems/367.lean#L108-L136), entry [PALOMAR-2026-12-09-000004](https://delphi.science/r/palomar/PALOMAR-2026-12-09-000004), already provides the Pell exponent 5/4. Use x+y√77=(351+40√77)^j, Q₁=x²+6xy−35y², Q₂=x²−30xy+253y². Direct expansion gives
    Q₁^5 Q₂ − (x²−77y²)^6 = 1728 y^5 E(x,y),
where coefficients of E in descending powers of x are
    (77,1540,−1749,−168630,−202125,7425264,7503125,−128304638).
Thus N=1728 y^5 E, N+1=Q₁^5Q₂. Along positive j, Q₁≍y² and Q₂≍y² since their leading coefficients evaluated at x/y→√77 are positive. Hence N≍y^12 and y^5 Q₁^5≍N^(5/4). We leave this chart unchanged. The new part is placing spare prime powers on both sides at once.

## Two nonsingular orbit phases

Work with α=351+40√77 in (Z/p^k Z)[√77]. The following rows give p, a period D mod p, an admissible starting index j₀, α^D mod p² as the pair (r,s), g(α^j₀) mod p² and the advance derivative [g(α^(j₀+D))−g(α^j₀)]/p mod p:
    p=17, D=16, j₀=7,  g=E:  (r,s)=(1,85),  g=51, derivative=3.
    p=29, D=10, j₀=3,  g=Q₂: (r,s)=(1,493), g=261, derivative=24.
These are elementary mod p² computations. The corresponding (x,y) mod p are (6,6) and (12,8); neither y nor Q₁ is zero in either row. Checked by the recurrence (x,y)→(351x+3080y,40x+351y); the same exact modular replay checked the first 24 lift levels in each row.

If j solves p^k|g, exactly one advance j+D p^(k−1)t with 0≤t<p solves p^(k+1)|g. Indeed binomial expansion of (α^D)^(p^(k−1)t) mod p^(k+1) transports the displayed first-order direction by p^k t. The derivative mod p is constant along the orbit section and nonzero. This yields one residue class modulo 16·17^(a−1) and one modulo 10·29^(b−1), respectively. Their gcd is exactly 2 and both classes remain odd. CRT therefore puts both divisibilities on the same index class with modulus L=80·17^(a−1)·29^(b−1). Choose its representative j in [L,2L). Then log N≍L, and for a,b≥5
    B₅(N) ≥ 17^a y^5,    B₅(N+1) ≥ 29^b Q₁^5.
The units checked in the two rows ensure these really are independent extras, not factors already counted in the two displayed fifth powers. Their product proves the log gain. If exact spare valuations are desired, lift one extra level on each side and pick any nonzero-error digit, then run the same CRT, increasing the allowed height by a constant factor only.

This strengthens the known r=5 consecutive-site lower bound, not the general B₂ upper-bound question in #367. The two lifts use spare cofactors on opposite sites; they are not a new exponent or a claimed bound for arbitrary adjacent integers.
